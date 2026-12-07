"""Tests for the literature-panel input checks (12_literature_panel.load_panel)."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
lit = importlib.import_module("12_literature_panel")


def _matrix() -> pd.DataFrame:
    return pd.DataFrame(np.array([[-7.0, 1.0], [-6.0, 2.0]]), index=["S1", "S2"], columns=["c1", "c2"])


def _panel(values: dict, ids=("c1", "c2")) -> pd.DataFrame:
    meta = {c: ["x"] * len(ids) for c in lit.META_COLS[1:]}
    meta["Mapping_confidence"] = ["High: exact", "Provisional"][: len(ids)]
    return pd.DataFrame({"Original_ID": list(ids), **meta, **values})


def _write(tmp_path, df) -> Path:
    p = tmp_path / "panel.csv"
    df.to_csv(p, index=False, encoding="utf-8-sig")
    return p


def test_accepts_panel_matching_cleaned_values(tmp_path):
    p = _write(tmp_path, _panel({"S2": [-6.0, 2.0], "S1": [-7.0, 1.0]}))  # column order must not matter
    annot = lit.load_panel(p, _matrix())
    assert list(annot.index) == ["c1", "c2"]


def test_rejects_changed_values(tmp_path):
    p = _write(tmp_path, _panel({"S1": [-7.0, 1.5], "S2": [-6.0, 2.0]}))
    with pytest.raises(ValueError, match="values differ"):
        lit.load_panel(p, _matrix())


def test_rejects_unknown_ids_and_missing_samples(tmp_path):
    with pytest.raises(ValueError, match="not in the cleaned matrix"):
        lit.load_panel(_write(tmp_path, _panel({"S1": [0.0, 0.0], "S2": [0.0, 0.0]}, ids=("c1", "zz"))), _matrix())
    with pytest.raises(ValueError, match="samples differ"):
        lit.load_panel(_write(tmp_path, _panel({"S1": [-7.0, 1.0]})), _matrix())
