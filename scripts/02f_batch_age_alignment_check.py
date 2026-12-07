"""Stage 4 QC: does the WHOLE metadata row move with the shift, or only sex and RQN?

Correcting diagnosis by the same shift is only justified if every field moved together.
Diagnosis itself cannot be used to test this without biasing later AD-vs-control analyses,
so two other recorded fields are tested instead:
  * batch (sequencing plate; plate effects are usually visible in expression)
  * age (weaker; age is only partly predictable from brain expression; "90+" read as 90)
For each segment of the two-break model and each shift, a model is trained on expression
PCs to predict the recorded field of metadata row i from data column i + shift (5-fold CV).
If the whole row moved, the best shift for batch and age should be the same as for sex/RQN.

Output: results/quality_control/stage4_cleaning/batch_age_alignment.json
"""

from __future__ import annotations

import importlib
import json

import numpy as np
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.model_selection import KFold, StratifiedKFold, cross_val_predict

c = importlib.import_module("02c_label_alignment_check")

SHIFTS = [-1, 0, 1, 2, 3]
BREAKS = (31, 69)  # sorted positions from 02c (b1 upper end of its range, b2) used for the proposed mapping


def pairs(n: int, rows: range, shift: int) -> tuple[list[int], list[int]]:
    p = [(i, i + shift) for i in rows if 0 <= i + shift < n]
    return [i for i, _ in p], [j for _, j in p]


def batch_accuracy(batch: np.ndarray, pcs: np.ndarray, rows: range, shift: int) -> tuple[float, float]:
    """CV accuracy predicting batch, and the accuracy of always guessing the commonest batch."""
    i, j = pairs(len(batch), rows, shift)
    y, x = batch[i], pcs[j]
    _, counts = np.unique(y, return_counts=True)
    folds = min(5, counts.min()) if counts.min() >= 2 else 2
    cv = StratifiedKFold(folds, shuffle=True, random_state=c.SEED) if counts.min() >= 2 else KFold(2, shuffle=True, random_state=c.SEED)
    pred = cross_val_predict(LogisticRegression(max_iter=5000), x, y, cv=cv)
    return float((pred == y).mean()), float(counts.max() / len(y))


def age_r(age: np.ndarray, pcs: np.ndarray, rows: range, shift: int) -> float:
    i, j = pairs(len(age), rows, shift)
    pred = cross_val_predict(LinearRegression(), pcs[j], age[i], cv=KFold(5, shuffle=True, random_state=c.SEED))
    return float(np.corrcoef(pred, age[i])[0, 1])


def main() -> None:
    order, meta, pcs = c.load_inputs()
    n = len(order)
    b1, b2 = BREAKS
    segments = {"segment_1 (shift 0 expected)": range(0, b1), "segment_2 (shift +1 expected)": range(b1, b2),
                "segment_3 (shift +2 expected)": range(b2, n)}
    batch = meta["batch"].to_numpy()
    # "90+" is the usual privacy cap for very old donors; treated as 90 for this check only
    age = meta["age"].str.replace("+", "", regex=False).astype(float).to_numpy()
    out = {}
    for name, rows in segments.items():
        res = {}
        for s in SHIFTS:
            acc, base = batch_accuracy(batch, pcs, rows, s)
            res[f"shift_{s}"] = {"batch_cv_accuracy": round(acc, 3), "batch_majority_baseline": round(base, 3),
                                 "age_cv_r": round(age_r(age, pcs, rows, s), 3)}
        res["best_shift_batch"] = max(SHIFTS, key=lambda s: res[f"shift_{s}"]["batch_cv_accuracy"])
        res["best_shift_age"] = max(SHIFTS, key=lambda s: res[f"shift_{s}"]["age_cv_r"])
        out[name] = res
    (c.OUT / "batch_age_alignment.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
