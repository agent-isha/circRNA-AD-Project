"""Tests for the leakage-safe pipeline components."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ml_components import DetectionFilter, StabilitySelector, detected  # noqa: E402


def test_detected_uses_each_samples_own_floor():
    X = np.array([[-7.0, -7.0, -5.0], [-6.0, -4.0, -6.0]])  # floors differ by sample
    assert detected(X).tolist() == [[False, False, True], [False, True, False]]


def test_detection_filter_learns_from_training_rows_only():
    train = np.array([[-7, 1, -7], [-7, 2, -7], [-7, 3, 0.5]], dtype=float)
    f = DetectionFilter(min_frac=0.5).fit(train)
    assert f.get_support().tolist() == [False, True, False]
    assert f.transform(np.array([[9.0, -1.0, 9.0]])).shape == (1, 1)


def test_stability_selector_finds_informative_feature():
    rng = np.random.default_rng(0)
    y = np.repeat([0, 1], 40)
    X = rng.normal(size=(80, 20))
    X[:, 3] += 3 * y
    s = StabilitySelector(threshold=0.6, n_subsamples=20, C=0.3).fit(X, y)
    assert s.get_support()[3] and s.frequency_[3] >= 0.9


def test_stability_selector_never_empty():
    rng = np.random.default_rng(1)
    s = StabilitySelector(threshold=1.01, min_features=2).fit(rng.normal(size=(30, 5)), np.repeat([0, 1], 15))
    assert s.get_support().sum() == 2
