"""Tests for the testable-set filter (step 8) and the BH adjustment (step 10)."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
prep = importlib.import_module("08_prepare_de_inputs")
summ = importlib.import_module("10_summarize_de")


def test_testable_mask_requires_threshold_in_every_group():
    diagnosis = pd.Series(["AD", "AD", "AD", "HC", "HC", "HC"], index=list("abcdef"))
    counts = pd.DataFrame(
        [[1, 1, 0, 1, 1, 0],   # 2 AD, 2 HC -> kept at min 2
         [5, 5, 5, 0, 0, 1],   # 3 AD, 1 HC -> dropped
         [0, 0, 0, 0, 0, 0]],  # never detected -> dropped
        index=["keep", "one_group", "zero"], columns=list("abcdef"))
    assert prep.testable_mask(counts, diagnosis, 2).tolist() == [True, False, False]


def test_bh_matches_scipy():
    p = pd.Series(np.random.default_rng(0).uniform(size=50), index=[f"c{i}" for i in range(50)])
    np.testing.assert_allclose(summ.bh(p).to_numpy(), stats.false_discovery_control(p.to_numpy()))
