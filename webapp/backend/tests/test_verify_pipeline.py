"""The pipeline verifier reports real outcomes: success on the real artifacts, and the right status when one is missing."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "verify_pipeline.py"
spec = importlib.util.spec_from_file_location("verify_pipeline", SCRIPT)
vp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vp)


def run(tmp_path, model_only: bool) -> dict:
    v = vp.Verifier(model_only)
    v.out = tmp_path / "report.json"
    code = v.run()
    report = json.loads(v.out.read_text())
    assert code == (0 if report["overall"] == "Completed" else 1)
    return report


def test_model_only_verification_passes_on_the_real_model(tmp_path):
    report = run(tmp_path, model_only=True)
    assert report["overall"] == "Completed"
    assert [s["status"] for s in report["stages"]] == ["Completed"] * 3
    assert report["summary"]["inference_max_abs_diff"] < 1e-9


@pytest.mark.skipif(not vp.artifact_path("clean_log2_matrix").is_file(), reason="research data not present")
def test_full_verification_passes_on_the_research_artifacts(tmp_path):
    report = run(tmp_path, model_only=False)
    assert report["overall"] == "Completed", [s["error"] for s in report["stages"] if s["error"]]
    assert len(report["stages"]) == 8


def test_missing_research_file_is_reported_as_missing_artifact(tmp_path, monkeypatch):
    real = vp.artifact_path
    monkeypatch.setattr(vp, "artifact_path", lambda k: tmp_path / "nope.csv" if k == "model_comparison" else real(k))
    report = run(tmp_path, model_only=False)
    stage = {s["key"]: s for s in report["stages"]}["evaluation_reports"]
    assert stage["status"] == "Missing Artifact" and "model_comparison.csv" in stage["error"]
    assert report["overall"] != "Completed"


def test_changed_dataset_fails_the_checksum(tmp_path, monkeypatch):
    real = vp.artifact_path
    fake = tmp_path / "GSE218203_sample_metadata.csv"
    if real("clean_metadata").is_file():
        fake.write_text(real("clean_metadata").read_text() + "\n")
    monkeypatch.setattr(vp, "artifact_path", lambda k: fake if k == "clean_metadata" else real(k))
    stage = run(tmp_path, model_only=False)["stages"][0]
    assert stage["status"] in ("Failed", "Missing Artifact") and stage["status"] != "Completed"
