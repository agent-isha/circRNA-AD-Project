"""Tests for the whole-profile out-of-distribution check."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from app.main import ALL_INPUTS, predictor
from app.profile import leave_one_out_limits, profile_metrics, spearman
from app.validation import parse_csv, validate

TEST_DATA = Path(__file__).resolve().parents[2] / "test_data"


def test_spearman_matches_scipy_with_ties():
    rng = np.random.default_rng(0)
    a = np.round(rng.normal(size=60))  # many ties, like zero-read floors
    b = a + rng.normal(size=60)
    assert spearman(a, b) == pytest.approx(stats.spearmanr(a, b).statistic)


def test_leave_one_out_limits_cover_every_training_row():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(30, 12))
    lim = leave_one_out_limits(X)
    for i in range(30):
        rest = np.delete(X, i, axis=0)
        m = profile_metrics(X[i], rest.mean(axis=0), rest.std(axis=0, ddof=1))
        assert m["correlation"] >= lim["min_correlation"] - 1e-12 and m["distance"] <= lim["max_distance"] + 1e-12


def _validated(name: str):
    samples, issues = parse_csv((TEST_DATA / name).read_text())
    assert not issues
    return [validate(s, predictor.card, ALL_INPUTS) for s in samples]


@pytest.mark.skipif(not TEST_DATA.exists(), reason="test_data not generated")
def test_profile_check_on_real_samples():
    """Training donors pass; blood (PBMC) is refused. Recorded limitation: dopamine neurons (SNDA) and one
    fibroblast pass this check, because 139 circRNAs cannot reliably tell those cell types apart."""
    import pandas as pd
    key = pd.read_csv(TEST_DATA / "answer_key.csv").set_index("sample_id")
    assert all(v.ok for v in _validated("A_training_donors.csv"))
    other = {v.sample_id: v for v in _validated("C_other_cell_types.csv")}
    pbmc = [sid for sid in other if key.loc[sid, "cell_type"] == "PBMC"]
    assert pbmc and all(not other[s].ok for s in pbmc)
    assert all(any("profile does not resemble" in i.message for i in other[s].issues) for s in pbmc)
