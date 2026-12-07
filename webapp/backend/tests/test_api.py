"""API, reliability and security tests (startup, model status, prediction edge cases, reports, dev-tool guards)."""

from __future__ import annotations

import base64
import json
import re
import shutil
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient

import app.main as main
from app.constants import DISCLAIMER
from app.model import load_model, log2_rpm
from app.validation import MAX_CSV_BYTES, MAX_SAMPLES, RESERVED

MODEL_DIR = Path(main.__file__).resolve().parents[1] / "model"
REF = pd.read_csv(Path(__file__).parent / "fixtures" / "training_reference.csv", index_col=0)
FEATS = main.predictor.features
client = TestClient(main.app, raise_server_exceptions=False)


def sample(sid: str = REF.index[0], **over) -> dict:
    row = REF.loc[sid]
    s = {"sample_id": sid, "cell_type": "TCPY", "unit": "bsj_read_count",
         "total_mapped_reads": int(row["total_mapped_reads"]), "values": {f: int(row[f]) for f in FEATS}}
    s.update(over)
    return s


def to_csv(samples: list[dict], columns: list[str] | None = None) -> str:
    cols = columns or list(RESERVED) + FEATS
    lines = [",".join(cols)]
    for s in samples:
        lines.append(",".join(str(s["values"][c]) if c in s["values"] else str(s.get(c, "")) for c in cols))
    return "\n".join(lines) + "\n"


def errors_of(result: dict) -> str:
    return " ".join(i["message"] for i in result["issues"] if i["level"] == "error")


def pdf_text(pdf: bytes) -> str:
    """Text drawn on the PDF pages (reportlab encodes page streams as ASCII85 + zlib)."""
    chunks = []
    for raw in re.findall(rb"stream\s*(.*?)endstream", pdf, re.S):
        raw = raw.strip()
        try:
            data = zlib.decompress(base64.a85decode(raw[:-2] if raw.endswith(b"~>") else raw))
        except (ValueError, zlib.error):
            continue
        chunks += [m.decode("latin-1") for m in re.findall(rb"\((.*?)(?<!\\)\)\s*Tj", data, re.S)]
    return re.sub(r"\s+", " ", " ".join(chunks))


# --- A. startup, health, model information -------------------------------------------------------------

def test_root_reports_service_and_model_state():
    r = client.get("/")
    assert r.status_code == 200
    assert r.json()["status"] == "ok" and r.json()["model_loaded"] is True


def test_health_reports_loaded_model_and_checksum():
    body = client.get("/api/health").json()
    card = json.loads((MODEL_DIR / "model_card.json").read_text())
    assert body["status"] == "ok" and body["model_loaded"] and body["model_sha256"] == card["model_sha256"]


def test_model_status_agrees_with_artifacts():
    st = client.get("/api/model").json()["status"]
    pipe = main.predictor.pipeline
    nonzero = int((pipe.named_steps["clf"].coef_ != 0).sum())
    assert st["loaded"] and st["preprocessing_verified"]
    assert st["feature_count"] == nonzero == 139
    assert st["n_inputs"] == len(pipe.named_steps["pick"].columns) == 8381
    assert st["n_after_detection_filter"] == 254
    assert st["classifier"] == "LogisticRegression" and st["threshold"] == 0.5
    assert all(c["ok"] for c in st["checks"]) and len(st["checks"]) >= 8
    assert "/" not in json.dumps(st["artifact"]).replace("\\/", "")  # no filesystem paths exposed


@pytest.fixture
def broken_state(monkeypatch, tmp_path):
    """Swap in a model state loaded from a damaged copy of the model directory; restored afterwards."""
    def make(damage):
        d = tmp_path / "model"
        shutil.copytree(MODEL_DIR, d)
        damage(d)
        monkeypatch.setattr(main, "STATE", load_model(d))
        return main.STATE
    return make


def test_missing_model_file_is_reported_not_hidden(broken_state):
    state = broken_state(lambda d: (d / "final_model.joblib").unlink())
    assert not state.loaded and "final_model.joblib" in state.error
    health = client.get("/api/health")
    assert health.status_code == 503 and health.json()["status"] == "degraded"
    r = client.get("/api/model")
    assert r.status_code == 503 and "final_model.joblib" in r.json()["detail"]["message"]
    r = client.post("/api/predict", json={"samples": [sample()]})
    assert r.status_code == 503 and r.json()["detail"]["code"] == "model_not_loaded"
    assert client.post("/api/predict-csv", json={"csv_text": to_csv([sample()])}).status_code == 503


def test_checksum_mismatch_refuses_to_load(broken_state):
    def tamper(d):
        card = json.loads((d / "model_card.json").read_text())
        card["model_sha256"] = "0" * 64
        (d / "model_card.json").write_text(json.dumps(card))
    state = broken_state(tamper)
    assert not state.loaded and "checksum" in state.error
    assert client.get("/api/diagnostics").json()["model"]["loaded"] is False


def test_card_feature_list_mismatch_refuses_to_load(broken_state):
    def drop_feature(d):
        card = json.loads((d / "model_card.json").read_text())
        card["features"] = card["features"][1:]
        (d / "model_card.json").write_text(json.dumps(card))
    assert not broken_state(drop_feature).loaded


# --- B. prediction ------------------------------------------------------------------------------------------

def test_valid_json_prediction_matches_saved_model():
    r = client.post("/api/predict", json={"samples": [sample(REF.index[3])]}).json()["results"][0]
    assert r["valid"] and r["probability"] == pytest.approx(REF.iloc[3]["reference_probability"], abs=1e-12)


def test_valid_csv_prediction_for_several_samples():
    ids = list(REF.index[:5])
    res = client.post("/api/predict-csv", json={"csv_text": to_csv([sample(i) for i in ids])}).json()
    assert res["file_issues"] == [] and [r["sample_id"] for r in res["results"]] == ids
    for r, sid in zip(res["results"], ids):
        assert r["probability"] == pytest.approx(REF.loc[sid, "reference_probability"], abs=1e-12)


def test_csv_column_order_does_not_change_the_result():
    shuffled = list(RESERVED) + list(np.random.default_rng(0).permutation(FEATS))
    a = client.post("/api/predict-csv", json={"csv_text": to_csv([sample()])}).json()["results"][0]
    b = client.post("/api/predict-csv", json={"csv_text": to_csv([sample()], shuffled)}).json()["results"][0]
    assert a["probability"] == b["probability"]


def test_probabilities_are_within_0_and_1_for_all_reference_samples():
    res = client.post("/api/predict-csv", json={"csv_text": to_csv([sample(i) for i in REF.index[:40]])}).json()
    probs = [r["probability"] for r in res["results"]]
    assert len(probs) == 40 and all(0 <= p <= 1 for p in probs)


@pytest.mark.parametrize("p, expected", [(0.5, "Control-class"), (0.5000001, "AD-class"), (0.4999, "Control-class"),
                                         (0.0, "Control-class"), (1.0, "AD-class")])
def test_threshold_is_strictly_greater_than_0_5(p, expected):
    assert main.classify(p) == expected


def test_missing_feature_column_in_csv():
    cols = list(RESERVED) + FEATS[1:]
    r = client.post("/api/predict-csv", json={"csv_text": to_csv([sample()], cols)}).json()["results"][0]
    assert not r["valid"] and "missing" in errors_of(r) and "probability" not in r


def test_extra_unknown_column_is_refused_and_known_extra_is_ignored():
    unknown = sample()
    unknown["values"]["my_notes"] = 1
    r = client.post("/api/predict", json={"samples": [unknown]}).json()["results"][0]
    assert not r["valid"] and "not circRNAs known" in errors_of(r)
    extra = sample()
    other = next(c for c in main.predictor.all_inputs if c not in set(FEATS))
    extra["values"][other] = 5
    r = client.post("/api/predict", json={"samples": [extra]}).json()["results"][0]
    assert r["valid"] and any(i["level"] == "info" and "ignored" in i["message"] for i in r["issues"])
    assert r["probability"] == pytest.approx(REF.iloc[0]["reference_probability"], abs=1e-12)


@pytest.mark.parametrize("value, message", [("abc", "non-numeric"), ("nan", "non-numeric"), ("inf", "non-numeric"),
                                            ("", "missing value"), (None, "missing value"), (-1, "negative")])
def test_invalid_and_missing_values(value, message):
    s = sample()
    s["values"][FEATS[0]] = value
    r = client.post("/api/predict", json={"samples": [s]}).json()["results"][0]
    assert not r["valid"] and message in errors_of(r)


@pytest.mark.parametrize("cell_type", ["SNDA", "PBMC", "tcpy-ish", ""])
def test_unsupported_cell_types_are_refused(cell_type):
    r = client.post("/api/predict", json={"samples": [sample(cell_type=cell_type)]}).json()["results"][0]
    assert not r["valid"] and "cell" in errors_of(r).lower()


@pytest.mark.parametrize("unit", ["log2_rpm", "fpb", "tpm", "RPM ", "counts"])
def test_unsupported_units_are_refused_not_converted(unit):
    r = client.post("/api/predict", json={"samples": [sample(unit=unit)]}).json()["results"][0]
    assert not r["valid"] and "not supported" in errors_of(r)


def test_duplicate_sample_ids_in_json_and_csv():
    r = client.post("/api/predict", json={"samples": [sample(), sample()]}).json()
    assert r["results"] == [] and "Duplicate" in r["file_issues"][0]["message"]
    r = client.post("/api/predict-csv", json={"csv_text": to_csv([sample(), sample()])}).json()
    assert r["results"] == [] and any("Duplicate sample_id" in i["message"] for i in r["file_issues"])


@pytest.mark.parametrize("reads, message", [(0, "positive whole number"), (-5, "positive whole number"),
                                            ("abc", "positive whole number"), (None, "positive whole number"),
                                            (58016993.5, "positive whole number"), (10_000, "far outside")])
def test_sample_metadata_total_mapped_reads(reads, message):
    r = client.post("/api/predict", json={"samples": [sample(total_mapped_reads=reads)]}).json()["results"][0]
    assert not r["valid"] and message in errors_of(r)


def test_constant_profile_is_refused_by_profile_check():
    s = sample()
    s["values"] = {f: 7 for f in FEATS}
    r = client.post("/api/predict", json={"samples": [s]}).json()["results"][0]
    assert not r["valid"] and r["profile"]["correlation"] == 0.0


# --- C. preprocessing consistency ---------------------------------------------------------------------------

def test_transform_matches_training_formula():
    lib = 58_016_993
    counts = np.array([0, 1, 7, 250])
    expected = np.log2((counts + 0.5) / (lib + 1) * 1e6)
    assert np.allclose(log2_rpm(counts, lib), expected, atol=0, rtol=1e-15)


def test_zero_counts_use_the_half_read_floor_and_fill_unused_inputs():
    lib = 60_000_000
    x = main.predictor.model_input(np.zeros(len(FEATS)), lib)
    floor = np.log2(0.5 / (lib + 1) * 1e6)
    assert x.shape == (1, 8381) and np.allclose(x.to_numpy(), floor)
    assert list(x.columns) == main.predictor.all_inputs


def test_rpm_and_read_counts_give_identical_predictions():
    s = sample()
    lib = s["total_mapped_reads"]
    rpm = sample(unit="rpm", values={f: v * 1e6 / lib for f, v in s["values"].items()})
    a, b = (client.post("/api/predict", json={"samples": [x]}).json()["results"][0] for x in (s, rpm))
    assert a["probability"] == pytest.approx(b["probability"], abs=1e-12)


def test_contributions_reconstruct_the_logit():
    r = client.post("/api/predict", json={"samples": [sample()]}).json()["results"][0]
    logit = r["intercept"] + sum(c["contribution"] for c in r["top_contributions"]) + r["other_contribution"]
    assert 1 / (1 + np.exp(-logit)) == pytest.approx(r["probability"], abs=1e-9)


# --- D. reports ----------------------------------------------------------------------------------------------

def test_pdf_report_contains_result_and_disclaimer():
    r = client.post("/api/report", json=sample())
    assert r.status_code == 200 and r.headers["content-type"] == "application/pdf" and r.content.startswith(b"%PDF")
    text = pdf_text(r.content)
    assert "academic research prototype" in text and "clinically validated" in text
    assert REF.index[0] in text


@pytest.mark.parametrize("bad", [{"unit": "tpm"}, {"cell_type": "SNDA"}, {"total_mapped_reads": -1}])
def test_report_refused_for_invalid_input(bad):
    r = client.post("/api/report", json=sample(**bad))
    assert r.status_code == 422 and "no report" in r.json()["detail"]["message"]


def test_report_csv_unknown_sample_and_bad_csv():
    csv_text = to_csv([sample()])
    assert client.post("/api/report-csv", json={"csv_text": csv_text, "sample_id": "nope"}).status_code == 404
    assert client.post("/api/report-csv", json={"csv_text": "a,b\n1,2\n", "sample_id": "x"}).status_code == 422


# --- E. security and reliability ----------------------------------------------------------------------------

def test_report_filename_cannot_contain_paths():
    r = client.post("/api/report", json=sample(sample_id="../../etc/passwd"))
    assert r.status_code == 200
    disp = r.headers["content-disposition"]
    assert "/" not in disp.split("filename=")[1] and ".." not in disp


def test_uploaded_content_is_never_executed():
    s = sample(sample_id="=cmd|' /C calc'!A0")
    s["values"][FEATS[0]] = "__import__('os').system('echo hacked')"
    r = client.post("/api/predict", json={"samples": [s]}).json()["results"][0]
    assert not r["valid"] and "non-numeric" in errors_of(r)


def test_size_and_sample_count_limits():
    too_big = "x" * (MAX_CSV_BYTES + 1)
    assert client.post("/api/predict-csv", json={"csv_text": too_big}).status_code in (413, 422)
    huge = client.post("/api/predict-csv", content=b"{" + b" " * (main.MAX_BODY_BYTES + 10) + b"}",
                       headers={"Content-Type": "application/json"})
    assert huge.status_code == 413
    many = [sample(sample_id=f"s{i}") for i in range(MAX_SAMPLES + 1)]
    assert client.post("/api/predict", json={"samples": many}).status_code == 422
    rows = to_csv([sample(sample_id=f"s{i}") for i in range(MAX_SAMPLES + 1)])
    r = client.post("/api/predict-csv", json={"csv_text": rows}).json()
    assert r["results"] == [] and any(f"At most {MAX_SAMPLES}" in i["message"] for i in r["file_issues"])


def test_no_arbitrary_file_access():
    for path in ("/api/../model/final_model.joblib", "/model/final_model.joblib", "/api/template.csv/../../app/main.py",
                 "/api/dev/artifacts/..%2F..%2Fapp%2Fmain.py", "/etc/passwd"):
        r = client.get(path)
        assert r.status_code in (403, 404) and b"import" not in r.content


def test_unexpected_errors_return_safe_json(monkeypatch):
    def boom(*_a, **_k):
        raise ValueError("secret detail /Users/someone/data.csv")
    monkeypatch.setattr(main, "run_all", boom)
    r = client.post("/api/predict", json={"samples": [sample()]})
    assert r.status_code == 500 and r.json()["detail"]["code"] == "internal_error"
    assert "secret" not in r.text and "/Users" not in r.text


def test_dev_tools_disabled_by_default(monkeypatch):
    monkeypatch.delenv("CIRCRNA_DEV_TOOLS", raising=False)
    assert client.get("/api/dev/tests").status_code == 403
    assert client.post("/api/dev/tests/run", headers={"X-Dev-Tools": "1"}).status_code == 403
    assert client.get("/api/dev/artifacts/model_comparison").status_code == 403


def test_dev_tools_refuse_remote_clients_even_when_enabled(monkeypatch):
    monkeypatch.setenv("CIRCRNA_DEV_TOOLS", "1")
    # TestClient's client host is "testclient", i.e. not this machine.
    assert client.post("/api/dev/tests/run", headers={"X-Dev-Tools": "1"}).status_code == 403
    assert client.get("/api/dev/artifacts/model_comparison").status_code == 403


def test_artifact_allow_list_rejects_unknown_keys(monkeypatch):
    from app import devtools
    monkeypatch.setenv("CIRCRNA_DEV_TOOLS", "1")
    local = TestClient(main.app, client=("127.0.0.1", 5000))
    assert local.get("/api/dev/artifacts/research_model").status_code == 404  # the pickle is not servable
    assert local.get("/api/dev/artifacts/app_model_card").status_code == 200
    assert local.post("/api/dev/tests/run").status_code == 403  # header missing
    assert "research_model" not in devtools.SERVABLE


def test_cors_allows_local_dev_ports_only():
    for origin, allowed in [("http://localhost:5173", True), ("http://localhost:5174", True),
                            ("http://127.0.0.1:5174", True), ("https://evil.example", False)]:
        r = client.options("/api/predict", headers={"Origin": origin, "Access-Control-Request-Method": "POST",
                                                    "Access-Control-Request-Headers": "content-type"})
        assert (r.headers.get("access-control-allow-origin") == origin) is allowed


def test_diagnostics_counts_real_predictions():
    before = client.get("/api/diagnostics").json()["stats"]["predictions_ok"]
    client.post("/api/predict", json={"samples": [sample()]})
    after = client.get("/api/diagnostics").json()["stats"]
    assert after["predictions_ok"] == before + 1 and after["last_prediction_at"] is not None


def test_disclaimer_is_returned_with_every_prediction():
    r = client.post("/api/predict", json={"samples": [sample()]}).json()
    assert r["disclaimer"] == DISCLAIMER
