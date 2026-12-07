"""Whole-profile similarity of a sample to the training neurons (out-of-distribution check).

Single-value range checks miss samples from another cell type, whose values can each be plausible while
the overall pattern is not. Two measures on the 139 model circRNAs (log2 RPM):
  * profile correlation: Spearman correlation between the sample's values and the training mean profile;
  * profile distance: root-mean-square z-score, using the training mean and SD of each circRNA.
Limits (fixed before testing on any non-training sample): each training sample is scored against the
other 82 (leave-one-out), and a new sample is refused if it is less similar than EVERY training sample
was, i.e. correlation below the lowest leave-one-out value or distance above the highest.
"""

from __future__ import annotations

import numpy as np


def _ranks(x: np.ndarray) -> np.ndarray:
    """Average ranks (ties share their mean rank), as in Spearman correlation."""
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x))
    ranks[order] = np.arange(len(x), dtype=float)
    _, inv, counts = np.unique(x, return_inverse=True, return_counts=True)
    sums = np.bincount(inv, weights=ranks)
    return (sums / counts)[inv]


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = _ranks(np.asarray(a, float)), _ranks(np.asarray(b, float))
    if ra.std() == 0 or rb.std() == 0:
        return 0.0  # a constant profile has no rank association; 0 (not NaN) so the profile check refuses it
    return float(np.corrcoef(ra, rb)[0, 1])


def profile_metrics(log2: np.ndarray, mean: np.ndarray, sd: np.ndarray) -> dict:
    z = (np.asarray(log2, float) - mean) / sd
    return {"correlation": spearman(log2, mean), "distance": float(np.sqrt(np.mean(z**2)))}


def leave_one_out_limits(train_log2: np.ndarray) -> dict:
    """Score each training sample against the others; the limits are the least similar training values."""
    scores = []
    for i in range(len(train_log2)):
        rest = np.delete(train_log2, i, axis=0)
        scores.append(profile_metrics(train_log2[i], rest.mean(axis=0), rest.std(axis=0, ddof=1)))
    corr = [s["correlation"] for s in scores]
    dist = [s["distance"] for s in scores]
    return {"min_correlation": float(min(corr)), "max_distance": float(max(dist)),
            "loo_correlation_median": float(np.median(corr)), "loo_distance_median": float(np.median(dist))}
