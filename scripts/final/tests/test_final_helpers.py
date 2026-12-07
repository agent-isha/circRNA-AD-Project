"""Tests for the shared helpers used by the final cleaning scripts."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from final_common import LOG_COLUMNS, diagnosis_group, log_rows, recover_counts, robust_z  # noqa: E402


def test_recover_counts_exact_multiples():
    counts = pd.DataFrame({"s1": [0, 1, 3, 10], "s2": [2, 0, 1, 5]})
    unit = pd.Series({"s1": 0.137, "s2": 0.0421})
    rec, u, dev = recover_counts(counts * unit)
    assert rec.equals(counts) and dev < 1e-9
    np.testing.assert_allclose(u.values, unit.values)


def test_recover_counts_reports_non_integer_ratio():
    _, _, dev = recover_counts(pd.DataFrame({"s": [1.0, 2.5]}))
    assert dev == 0.5


def test_diagnosis_group_pools_ad_subtypes_only():
    assert [diagnosis_group(s) for s in ("AD", "AD_VaD", "AD_LBD", "Control", "Other", "NA")] == \
        ["AD", "AD", "AD", "Control", "Other", "NA"]


def test_log_rows_format_and_broadcast():
    log = log_rows(["a", "b"], "DS", "op", "why", "x", pd.Series(["y1", "y2"]))
    assert list(log.columns) == LOG_COLUMNS and log["Final_Value"].tolist() == ["y1", "y2"]


def test_robust_z_flags_outlier():
    z = robust_z(pd.Series([10, 11, 9, 10, 12, 10, 50]))
    assert z.iloc[-1] > 3.5 and z.iloc[:-1].abs().max() < 3.5
