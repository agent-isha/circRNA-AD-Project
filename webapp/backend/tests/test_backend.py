"""Backend tests: exact model reproduction, contributions, validation rules and API endpoints."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient

from app.main import ALL_INPUTS, app, predictor
from app.validation import SampleInput, parse_csv, validate

FIXTURE = Path(__file__).parent / "fixtures" / "training_reference.csv"
REF = pd.read_csv(FIXTURE, index_col=0)
FEATS = predictor.features
client = TestClient(app)


def sample_from_row(sid: str, unit: str = "bsj_read_count") -> SampleInput:
    row = REF.loc[sid]
    lib = int(row["total_mapped_reads"])
    vals = {f: int(row[f]) for f in FEATS}
    if unit == "rpm":
        vals = {f: v * 1e6 / lib for f, v in vals.items()}
    return SampleInput(sid, unit, lib, vals, "TCPY")


def payload(s: SampleInput) -> dict:
    return {"sample_id": s.sample_id, "cell_type": s.cell_type, "unit": s.unit, "total_mapped_reads": s.total_mapped_reads, "values": s.values}


# --- model reproduction ---------------------------------------------------------------

def test_app_reproduces_saved_model_on_all_training_samples():
    """139 inputs + zero-read fill give exactly the saved model's output on the full 8,381-circRNA matrix."""
    for sid, row in REF.iterrows():
        p = predictor.predict(row[FEATS].to_numpy(float), float(row["total_mapped_reads"]))["probability"]
        assert p == pytest.approx(row["reference_probability"], abs=1e-12), sid


def test_contributions_add_up_to_the_model_logit():
    row = REF.iloc[0]
    pred = predictor.predict(row[FEATS].to_numpy(float), float(row["total_mapped_reads"]))
    total = predictor.intercept + sum(c.contribution for c in pred["contributions"])
    assert total == pytest.approx(pred["logit"])
    assert 1 / (1 + np.exp(-total)) == pytest.approx(pred["probability"], abs=1e-9)


def test_feature_order_matches_pipeline_columns():
    order = [predictor.all_inputs.index(f) for f in FEATS]
    assert order == sorted(order) and len(FEATS) == 139


# --- validation -------------------------------------------------------------------------

def test_every_training_sample_passes_validation():
    for sid in REF.index:
        v = validate(sample_from_row(sid), predictor.card, ALL_INPUTS)
        assert v.ok, (sid, v.issues)


def test_rpm_input_gives_same_counts_as_read_counts():
    sid = REF.index[3]
    a = validate(sample_from_row(sid), predictor.card, ALL_INPUTS)
    b = validate(sample_from_row(sid, "rpm"), predictor.card, ALL_INPUTS)
    assert b.ok and np.array_equal(a.counts, b.counts)


def errors(s: SampleInput) -> str:
    v = validate(s, predictor.card, ALL_INPUTS)
    return " | ".join(i.message for i in v.issues if i.level == "error")


@pytest.mark.parametrize("mutate, expected", [
    (lambda s: s.values.pop(FEATS[0]), "missing"),
    (lambda s: s.values.__setitem__(FEATS[0], ""), "missing value"),
    (lambda s: s.values.__setitem__(FEATS[0], "abc"), "non-numeric"),
    (lambda s: s.values.__setitem__(FEATS[0], -2.5), "log-transformed"),
    (lambda s: s.values.__setitem__(FEATS[0], 1.7), "whole numbers"),
    (lambda s: s.values.__setitem__("chrZ_1_2", 3), "not circRNAs known"),
    (lambda s: setattr(s, "unit", "log2_rpm"), "not supported"),
    (lambda s: setattr(s, "total_mapped_reads", 1000), "far outside"),
    (lambda s: setattr(s, "total_mapped_reads", "12.5"), "positive whole number"),
    (lambda s: setattr(s, "sample_id", " "), "sample_id is empty"),
    (lambda s: setattr(s, "cell_type", ""), "cell_type is required"),
    (lambda s: setattr(s, "cell_type", "SNDA"), "not supported"),
])
def test_invalid_inputs_are_rejected_with_explanation(mutate, expected):
    s = sample_from_row(REF.index[0])
    mutate(s)
    assert expected in errors(s)


def test_hg38_ids_get_a_hint():
    s = sample_from_row(REF.index[0])
    f = predictor.card["features"][0]
    s.values[f["hg38_id"]] = s.values.pop(f["feature_id"])
    assert "hg38" in errors(s)


def test_rpm_that_is_not_whole_reads_is_rejected():
    s = sample_from_row(REF.index[0], "rpm")
    s.values[FEATS[0]] = 0.123456
    assert "whole read counts" in errors(s)


def test_too_sparse_and_out_of_range_samples_are_refused():
    sparse = sample_from_row(REF.index[0])
    sparse.values = {f: 0 for f in FEATS}
    assert "too sparse" in errors(sparse)
    extreme = sample_from_row(REF.index[0])
    extreme.values = {f: 50_000 for f in FEATS}
    assert "outside the range seen in training" in errors(extreme)


def test_csv_duplicates_and_missing_columns():
    _, issues = parse_csv("sample_id,unit,total_mapped_reads,a,a\nx,rpm,1,1,1\n")
    assert any("Duplicate column" in i.message for i in issues)
    _, issues = parse_csv("sample_id,a\nx,1\n")
    assert any("Missing required column" in i.message for i in issues)
    text = (Path(__file__).parents[1] / "model" / "template.csv").read_text()
    head, row = text.strip().split("\n")
    _, issues = parse_csv(f"{head}\n{row}\n{row}\n")
    assert any("Duplicate sample_id" in i.message for i in issues)


# --- API ----------------------------------------------------------------------------------

def test_template_round_trip_predicts():
    csv_text = client.get("/api/template.csv").text
    r = client.post("/api/predict-csv", json={"csv_text": csv_text}).json()
    res = r["results"][0]
    assert res["valid"] and 0 <= res["probability"] <= 1 and len(res["top_contributions"]) == 15
    example = json.loads((Path(__file__).parents[1] / "model" / "example_sample.json").read_text())
    assert res["probability"] == pytest.approx(example["research_model_probability"], abs=1e-12)


def test_predict_json_and_classification_threshold():
    r = client.post("/api/predict", json={"samples": [payload(sample_from_row(REF.index[5]))]}).json()
    res = r["results"][0]
    assert res["classification"] == ("AD-class" if res["probability"] > 0.5 else "Control-class")


def test_invalid_sample_returns_issues_not_probability():
    s = sample_from_row(REF.index[0])
    s.unit = "fpb"
    res = client.post("/api/predict", json={"samples": [payload(s)]}).json()["results"][0]
    assert not res["valid"] and "probability" not in res


def test_report_pdf_and_refusal():
    good = client.post("/api/report", json=payload(sample_from_row(REF.index[0])))
    assert good.status_code == 200 and good.content.startswith(b"%PDF")
    bad = payload(sample_from_row(REF.index[0]))
    bad["unit"] = "tpm"
    assert client.post("/api/report", json=bad).status_code == 422


def test_model_endpoint_lists_features_and_disclaimer():
    m = client.get("/api/model").json()
    assert len(m["features"]) == 139 and "not a clinically validated diagnosis" in m["disclaimer"]


def test_report_from_csv_by_sample_id():
    csv_text = client.get("/api/template.csv").text
    sid = csv_text.split("\n")[1].split(",")[0]
    assert client.post("/api/report-csv", json={"csv_text": csv_text, "sample_id": sid}).content.startswith(b"%PDF")
    assert client.post("/api/report-csv", json={"csv_text": csv_text, "sample_id": "nope"}).status_code == 404
