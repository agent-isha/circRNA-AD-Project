"""12: nested-CV test of the user's literature-derived circRNA panel on GSE218203.

Input: a CSV whose first six columns describe each circRNA (Original_ID, literature name,
mapping method/confidence/note) followed by the 83 GSE218203 samples on the cleaned log2-RPM scale.
The panel was chosen from published AD circRNA papers, not from GSE218203 labels, so testing it
here involves no selection leakage.

Design (fixed before running; identical to 07 so results are directly comparable):
  * same 83 samples, outer 5-fold x seeds 0-4, inner 4-fold, inner scoring ROC-AUC, threshold 0.5;
  * same detection filter (>= 20% of TRAINING samples), fitted inside each training fold;
  * PRIMARY: L2 logistic regression on the panel.
  * secondary: Elastic-Net (the current best model's family), random forest, panel + clinical
    covariates, and the 5 exact-coordinate ("High" confidence) rows only.
  * comparison with the 07 results (same splits), paired bootstrap of AUC differences;
  * full-procedure permutation test for the primary model;
  * random-panel check: 200 random panels of the same size drawn from circRNAs that pass the same
    label-free detection rule, to ask whether literature circRNAs beat arbitrary circRNAs.
Outputs: final_research_results/Literature_Panel/
Run: python3 12_literature_panel.py <panel.csv> [n_permutations] [n_random_panels]
"""

from __future__ import annotations

import importlib
import pickle
import shutil
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from ml_components import DetectionFilter, detected
from research_common import CV_SEEDS, OUT, SEED, WORK, sha256, write_json

cv = importlib.import_module("07_ml_nested_cv")
ev = importlib.import_module("09_ml_evaluate")

OUTDIR = OUT / "Literature_Panel"
META_COLS = ["Original_ID", "Literature_candidate_name(s)", "Known_literature_circRNA_ID(s)",
             "Mapping_method", "Mapping_confidence", "Mapping_note"]
COMPARE_WITH = ["LR_ElasticNet_all", "LR_L2_all", "Covariates_only_LR", "Dummy_majority"]


def load_panel(path: Path, X: pd.DataFrame) -> pd.DataFrame:
    """Read the panel file and check it against the cleaned matrix (IDs, samples and values)."""
    panel = pd.read_csv(path, encoding="utf-8-sig")
    missing_meta = [c for c in META_COLS if c not in panel.columns]
    if missing_meta:
        raise ValueError(f"missing annotation columns: {missing_meta}")
    if panel["Original_ID"].duplicated().any():
        raise ValueError("duplicate circRNA IDs in panel")
    unknown = sorted(set(panel["Original_ID"]) - set(X.columns))
    if unknown:
        raise ValueError(f"{len(unknown)} panel IDs not in the cleaned matrix, e.g. {unknown[:3]}")
    samples = [c for c in panel.columns if c not in META_COLS]
    if set(samples) != set(X.index):
        raise ValueError("panel samples differ from the cleaned GSE218203 samples")
    values = panel.set_index("Original_ID")[samples].T.loc[X.index]
    diff = np.abs(values.to_numpy(float) - X.loc[:, values.columns].to_numpy(float)).max()
    if diff > 1e-6:
        raise ValueError(f"panel values differ from cleaned log2 RPM (max diff {diff:.3g})")
    return panel.set_index("Original_ID")[META_COLS[1:]]


def panel_configs(ids: list, exact: list) -> dict:
    filt = [("detect", DetectionFilter(cv.MIN_DETECT)), ("scale", StandardScaler())]
    lr2 = LogisticRegression(**cv.LR2)
    return {
        "Lit_LR_L2 [PRIMARY]": dict(group="Literature panel", pipe=cv.circ_part(ids, [*filt, ("clf", clone(lr2))]),
                                    grid={"clf__C": cv.C_GRID}),
        "Lit_LR_ElasticNet": dict(group="Literature panel", pipe=cv.circ_part(ids, [*filt, ("clf", LogisticRegression(
            penalty="elasticnet", solver="saga", max_iter=20000))]),
            grid={"clf__C": [0.01, 0.03, 0.1, 0.3, 1.0], "clf__l1_ratio": [0.2, 0.5, 0.8]}),
        "Lit_RandomForest": dict(group="Literature panel", pipe=cv.circ_part(ids, [*filt, ("clf", RandomForestClassifier(
            n_estimators=300, random_state=SEED, n_jobs=1))]), random=12,
            grid={"clf__max_depth": [None, 2, 3], "clf__min_samples_leaf": [1, 3, 5],
                  "clf__max_features": ["sqrt", None], "clf__class_weight": [None, "balanced"]}),
        "Lit_plus_covariates_LR": dict(group="Literature panel + covariates", pipe=Pipeline([
            ("features", ColumnTransformer([("circ", Pipeline(filt), ids), ("cov", StandardScaler(), cv.COVARIATES)])),
            ("clf", clone(lr2))]), grid={"clf__C": cv.C_GRID}),
        "Lit_exact_only_LR": dict(group="Literature panel (exact coordinates only)",
                                  pipe=cv.circ_part(exact, [*filt, ("clf", clone(lr2))]), grid={"clf__C": cv.C_GRID}),
    }


def mean_auc(res: dict, y) -> tuple[float, float]:
    aucs = [roc_auc_score(y, s["score"]) for s in res["seeds"].values()]
    return float(np.mean(aucs)), float(np.std(aucs))


def summarize(name: str, res: dict, y: np.ndarray, rng) -> dict:
    per_seed = pd.DataFrame([ev.metrics(y, s["score"], s["pred"]) for s in res["seeds"].values()])
    s0 = res["seeds"][0]
    row = {"Model": name, **{f"{k}_mean": per_seed[k].mean() for k in per_seed.columns if k not in ("TP", "TN", "FP", "FN")},
           "ROC_AUC_sd": per_seed["ROC_AUC"].std(ddof=0), **ev.boot_ci(y, s0["score"], s0["pred"], rng),
           **{k: int(v) for k, v in ev.metrics(y, s0["score"], s0["pred"]).items() if k in ("TP", "TN", "FP", "FN")}}
    sel = [f["selected"] for f in s0["folds"]] if s0["folds"] else []
    row["Median_features_used"] = float(np.median([len(f) for f in sel])) if sel else np.nan
    return row


def permutation(cfg: dict, X, y, n_perm: int) -> dict:
    observed = roc_auc_score(y, cv.nested_cv(cfg, X, y, seeds=[0], keep_details=False)["seeds"][0]["score"])
    rng = np.random.default_rng(SEED)
    null = []
    for _ in range(n_perm):
        yp = rng.permutation(y.to_numpy())
        null.append(roc_auc_score(yp, cv.nested_cv(cfg, X, y, labels=yp, seeds=[0], keep_details=False)["seeds"][0]["score"]))
    null = np.array(null)
    return {"observed_auc_seed0": observed, "n_permutations": n_perm,
            "p_value": (1 + (null >= observed).sum()) / (1 + n_perm), "null_mean": null.mean(),
            "null_95th": float(np.quantile(null, 0.95))}


def random_panels(X, y, circ: list, size: int, n: int) -> np.ndarray:
    """AUC (seed 0) of L2 LR on random circRNA panels; candidates pass the label-free 20% detection rule."""
    det = pd.Series(detected(X[circ].to_numpy()).mean(axis=0), index=circ)
    pool = det.index[det >= cv.MIN_DETECT].to_numpy()
    rng = np.random.default_rng(SEED + 1)
    aucs = []
    for _ in range(n):
        ids = list(rng.choice(pool, size, replace=False))
        cfg = dict(pipe=cv.circ_part(ids, [("scale", StandardScaler()), ("clf", LogisticRegression(**cv.LR2))]),
                   grid={"clf__C": cv.C_GRID})
        aucs.append(roc_auc_score(y, cv.nested_cv(cfg, X, y, seeds=[0], keep_details=False)["seeds"][0]["score"]))
    return np.array(aucs)


def main(path: Path, n_perm: int, n_random: int) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    X, y, circ, _ = cv.build_inputs()
    annot = load_panel(path, X)
    ids = list(annot.index)
    exact = [i for i in ids if annot.loc[i, "Mapping_confidence"].startswith("High")]
    # The detection filter uses each sample's minimum as its zero floor; check the panel columns keep it.
    assert np.allclose(X[ids].min(axis=1), X[circ].min(axis=1)), "panel columns do not contain each sample's floor"
    shutil.copy(path, OUTDIR / "input_literature_panel.csv")

    full_det = pd.Series(detected(X[ids].to_numpy()).mean(axis=0), index=ids)
    annot.assign(Detection_fraction_all_samples=full_det.round(3),
                 Passes_20pct_rule_all_samples=full_det >= cv.MIN_DETECT).to_csv(OUTDIR / "panel_detection.csv")

    yv = y.to_numpy()
    rng = np.random.default_rng(SEED)
    rows, results = [], {}
    for name, cfg in panel_configs(ids, exact).items():
        t0 = time.time()
        res = cv.nested_cv(cfg, X, y)
        results[name] = res
        rows.append({"Group": cfg["group"], **summarize(name, res, yv, rng)})
        print(f"{name:28s} AUC {mean_auc(res, yv)[0]:.3f} +/- {mean_auc(res, yv)[1]:.3f} ({time.time() - t0:.0f}s)", flush=True)
    (WORK / "literature_panel").mkdir(parents=True, exist_ok=True)
    with open(WORK / "literature_panel" / "literature_panel_results.pkl", "wb") as fh:
        pickle.dump({"results": results, "y": yv, "sample_ids": list(X.index)}, fh)

    previous = {}
    for name in COMPARE_WITH:
        with open(WORK / "ml" / f"{name}.pkl", "rb") as fh:
            previous[name] = pickle.load(fh)
        assert previous[name]["sample_ids"] == list(X.index), f"{name}: sample order differs, splits would not match"
    for name in COMPARE_WITH:
        rows.append({"Group": "Earlier models (07, same splits)", **summarize(name, previous[name], yv, rng)})
    table = pd.DataFrame(rows)

    primary = results["Lit_LR_L2 [PRIMARY]"]["seeds"][0]["score"]
    diffs = {f"Lit_LR_L2 minus {n}": ev.paired_diff(yv, primary, previous[n]["seeds"][0]["score"], rng) for n in COMPARE_WITH}
    table.to_csv(OUTDIR / "literature_panel_model_comparison.csv", index=False)

    selected = pd.Series([f for fold in results["Lit_LR_L2 [PRIMARY]"]["seeds"].values() for fo in fold["folds"]
                          for f in fo["selected"]]).value_counts() / (len(CV_SEEDS) * cv.OUTER_FOLDS)
    selected.rename("Fraction_of_25_training_folds").to_frame().join(annot).to_csv(OUTDIR / "primary_features_used.csv")

    t0 = time.time()
    perm = permutation(panel_configs(ids, exact)["Lit_LR_L2 [PRIMARY]"], X, y, n_perm)
    print(f"permutation done ({time.time() - t0:.0f}s): p = {perm['p_value']:.3f}", flush=True)
    size = int(np.median([len(fo["selected"]) for fo in results["Lit_LR_L2 [PRIMARY]"]["seeds"][0]["folds"]]))
    t0 = time.time()
    rand = random_panels(X, y, circ, size, n_random)
    pd.DataFrame({"random_panel_auc_seed0": rand}).to_csv(OUTDIR / "random_panel_null.csv", index=False)
    print(f"random panels done ({time.time() - t0:.0f}s)", flush=True)
    obs = perm["observed_auc_seed0"]
    write_json(OUTDIR / "literature_panel_summary.json", {
        "input_file_sha256": sha256(path), "n_panel_rows": len(ids), "n_exact_coordinate_rows": len(exact),
        "n_rows_passing_20pct_detection_all_samples": int((full_det >= cv.MIN_DETECT).sum()),
        "paired_bootstrap_auc_difference_CI95_seed0": diffs, "permutation_primary": perm,
        "random_panels": {"panel_size": size, "n": n_random, "mean_auc": rand.mean(), "q95": float(np.quantile(rand, 0.95)),
                          "fraction_random_ge_literature": float((rand >= obs).mean())}})
    cols = ["Group", "Model", "ROC_AUC_mean", "ROC_AUC_sd", "ROC_AUC_CI95", "Balanced_accuracy_mean", "Sensitivity_mean",
            "Specificity_mean", "Median_features_used"]
    print(table[cols].round(3).to_string(index=False))
    print("paired AUC differences:", diffs)
    print("random panels: mean", rand.mean().round(3), "fraction >= literature", (rand >= obs).mean().round(3))


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=UserWarning)  # liblinear/saga convergence notes, as in 07
    main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 200, int(sys.argv[3]) if len(sys.argv) > 3 else 200)
