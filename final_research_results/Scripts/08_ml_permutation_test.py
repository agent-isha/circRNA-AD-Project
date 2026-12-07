"""08: label-permutation test of the FULL nested procedure (selection + tuning + evaluation).

For each permutation the diagnosis labels are shuffled and the complete nested CV (outer seed 0)
is rerun from scratch. The observed statistic is the outer seed-0 out-of-fold ROC-AUC with the
true labels. p = (1 + #null >= observed) / (1 + n_permutations).
Run: python3 08_ml_permutation_test.py "<config name>" <n_permutations>
"""

from __future__ import annotations

import importlib
import sys
import time

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from research_common import SEED, WORK, write_json

cv = importlib.import_module("07_ml_nested_cv")


def main(name: str, n_perm: int) -> None:
    X, y, circ, panel = cv.build_inputs()
    cfg = cv.configs(circ, panel)[name]
    observed = roc_auc_score(y, cv.nested_cv(cfg, X, y, seeds=[0], keep_details=False)["seeds"][0]["score"])
    rng = np.random.default_rng(SEED)
    null = []
    t0 = time.time()
    for i in range(n_perm):
        yp = rng.permutation(y.to_numpy())
        s = cv.nested_cv(cfg, X, y, labels=yp, seeds=[0], keep_details=False)["seeds"][0]["score"]
        null.append(roc_auc_score(yp, s))
        if (i + 1) % 25 == 0:
            print(f"{i + 1}/{n_perm} ({time.time() - t0:.0f}s)", flush=True)
    null = np.array(null)
    p = (1 + (null >= observed).sum()) / (1 + n_perm)
    tag = name.split(" ")[0]
    pd.DataFrame({"null_auc": null}).to_csv(WORK / "ml" / f"permutation_null_{tag}.csv", index=False)
    res = {"config": name, "observed_auc_seed0": observed, "n_permutations": n_perm, "p_value": p,
           "null_mean": float(null.mean()), "null_95th": float(np.quantile(null, 0.95)),
           "procedure": "labels shuffled; full nested CV (detection filter, scaling, selection, tuning) rerun per permutation"}
    write_json(WORK / "ml" / f"permutation_{tag}.json", res)
    print(res)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
