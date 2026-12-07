"""Pipeline components for the GSE218203 classifiers (importable, so saved models can be reloaded).

DetectionFilter   label-free: keeps circRNAs detected in >= min_frac of TRAINING samples.
                  In the log2 matrix a zero-read value equals that sample's minimum (its floor), so
                  "detected" = value above the sample's own minimum. Fitted on training folds only.
StabilitySelector stability selection inside the training data: an L1 logistic regression is fitted
                  on n_subsamples random half-samples; features chosen in >= threshold of them are kept.
"""

from __future__ import annotations

import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.feature_selection import SelectorMixin
from sklearn.linear_model import LogisticRegression
from sklearn.utils.validation import check_is_fitted


def detected(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=float)
    return X > (X.min(axis=1, keepdims=True) + 1e-9)


class DetectionFilter(SelectorMixin, BaseEstimator):
    def __init__(self, min_frac: float = 0.2):
        self.min_frac = min_frac

    def fit(self, X, y=None):
        self.n_features_in_ = np.asarray(X).shape[1]
        self.mask_ = detected(X).mean(axis=0) >= self.min_frac
        return self

    def _get_support_mask(self):
        check_is_fitted(self, "mask_")
        return self.mask_


class StabilitySelector(SelectorMixin, BaseEstimator):
    def __init__(self, threshold: float = 0.6, n_subsamples: int = 30, C: float = 0.5, min_features: int = 3,
                 random_state: int = 0):
        self.threshold = threshold
        self.n_subsamples = n_subsamples
        self.C = C
        self.min_features = min_features
        self.random_state = random_state

    def fit(self, X, y):
        X, y = np.asarray(X, dtype=float), np.asarray(y)
        rng = np.random.default_rng(self.random_state)
        freq = np.zeros(X.shape[1])
        for _ in range(self.n_subsamples):
            idx = np.concatenate([rng.choice(np.flatnonzero(y == c), size=max(2, (y == c).sum() // 2), replace=False)
                                  for c in np.unique(y)])
            lr = LogisticRegression(penalty="l1", solver="liblinear", C=self.C, max_iter=2000)
            lr.fit(X[idx], y[idx])
            freq += lr.coef_.ravel() != 0
        self.frequency_ = freq / self.n_subsamples
        mask = self.frequency_ >= self.threshold
        if mask.sum() < self.min_features:  # never return an empty panel: keep the most frequent
            mask = np.zeros_like(mask)
            mask[np.argsort(-self.frequency_)[: self.min_features]] = True
        self.mask_ = mask
        self.n_features_in_ = X.shape[1]
        return self

    def _get_support_mask(self):
        check_is_fitted(self, "mask_")
        return self.mask_


class ColumnPicker(TransformerMixin, BaseEstimator):
    """Select named columns from a DataFrame (keeps circRNA and covariate inputs separate)."""

    def __init__(self, columns=None):
        self.columns = columns

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        return X[list(self.columns)]

    def get_feature_names_out(self, input_features=None):
        return np.asarray(self.columns, dtype=object)
