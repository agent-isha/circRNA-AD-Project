"""10: fit the selected configuration on all 83 GSE218203 donors and save it with its metadata.

The full-data fit repeats the configuration's own tuning (4-fold inner CV on all 83 samples) and
then refits. Its performance is NOT measured here: the only performance estimate is the nested CV
in model_comparison.csv. The full-data model has not been tested on independent data.

Outputs (Machine_Learning/final_model/):
  final_model.joblib, final_model_metadata.json, final_model_features.csv (weights + annotation),
  final_features_vs_covariates.csv (proxy check), figures/feature_importance_final_model.png
"""

from __future__ import annotations

import importlib
import json
import platform

import joblib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy  # noqa: E402
import sklearn  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.base import clone  # noqa: E402
from sklearn.model_selection import GridSearchCV, RandomizedSearchCV, StratifiedKFold  # noqa: E402

from research_common import C218, CV_SEEDS, FIG, INNER_FOLDS, ML, SEED, THRESHOLD, ensure_dirs, load_218, sha256, write_json  # noqa: E402

cv = importlib.import_module("07_ml_nested_cv")
OUT = ML / "final_model"


def weights(best, names_all: list) -> pd.DataFrame:
    used = cv.selected_features(best, names_all)
    clf = best.named_steps["clf"]
    if hasattr(clf, "coef_"):
        w = clf.coef_.ravel()
        if len(w) != len(used):  # L1/EN: selected_features already dropped zero weights
            w = w[w != 0]
        return pd.DataFrame({"feature": used, "weight": w, "kind": "standardised log-odds coefficient"})
    if hasattr(clf, "feature_importances_"):
        return pd.DataFrame({"feature": used, "weight": clf.feature_importances_, "kind": "impurity importance"})
    return pd.DataFrame({"feature": used, "weight": np.nan, "kind": "n/a"})


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    sel = json.loads((ML / "model_selection.json").read_text())
    name = sel["selected"]
    X, y, circ, panel = cv.build_inputs()
    cfg = cv.configs(circ, panel)[name]
    inner = StratifiedKFold(INNER_FOLDS, shuffle=True, random_state=SEED + 100)
    if cfg["grid"]:
        cls = RandomizedSearchCV if cfg.get("random") else GridSearchCV
        kw = dict(n_iter=cfg["random"], random_state=SEED) if cfg.get("random") else {}
        search = cls(clone(cfg["pipe"]), cfg["grid"], cv=inner, scoring="roc_auc", n_jobs=-1, refit=True, **kw).fit(X, y)
        best, params, inner_auc = search.best_estimator_, search.best_params_, search.best_score_
    else:
        best, params, inner_auc = clone(cfg["pipe"]).fit(X, y), {}, None
    joblib.dump(best, OUT / "final_model.joblib")

    w = weights(best, list(X.columns))
    ann = pd.read_csv(C218 / "GSE218203_circRNA_annotations.csv", keep_default_na=False).set_index("Original_ID")
    w["Host_gene"] = [ann.at[f, "Host_Gene_hg19_RefSeq"] if f in ann.index else "(covariate)" for f in w["feature"]]
    w["hg38_ID"] = [ann.at[f, "hg38_ID"] if f in ann.index else "" for f in w["feature"]]
    w = w.reindex(w["weight"].abs().sort_values(ascending=False).index)
    w.to_csv(OUT / "final_model_features.csv", index=False)

    # proxy check: are the most influential circRNAs just tracking RIN, age, PMI, depth or batch?
    _, _, meta = load_218()
    covs = pd.DataFrame({"Age": meta["Age"], "PMI_hours": meta["PMI_hours"], "RIN": meta["RIN"],
                         "log2Detected": np.log2(X[circ].gt(X[circ].min(axis=1), axis=0).sum(axis=1)),
                         "log2MappedReads": np.log2(meta["Total_mapped_reads"])})
    rows = []
    for f in [f for f in w["feature"] if f in circ][:25]:
        r = {"feature": f, "Host_gene": ann.at[f, "Host_Gene_hg19_RefSeq"]}
        for c in covs:
            r[f"rho_{c}"], r[f"p_{c}"] = stats.spearmanr(X[f], covs[c])
        r["p_batch"] = stats.mannwhitneyu(X[f][meta["Batch"].astype(str) == "10"], X[f][meta["Batch"].astype(str) == "11"]).pvalue
        rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "final_features_vs_covariates.csv", index=False)

    top = w.head(25).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.barh(range(len(top)), top["weight"], color=np.where(top["weight"] > 0, "#c0392b", "#2471a3"))
    ax.set_yticks(range(len(top)), [f"{g} | {f[:26]}" for g, f in zip(top["Host_gene"], top["feature"])], fontsize=6)
    ax.axvline(0, c="k", lw=0.5)
    ax.set(xlabel=top["kind"].iloc[0] + " (red = higher in AD)", title=f"Final model ({name}): top {len(top)} of {len(w)} features")
    ax.title.set_fontsize(9)
    fig.tight_layout()
    fig.savefig(FIG / "feature_importance_final_model.png", dpi=150)
    plt.close(fig)

    steps = {}
    for k, step in best.named_steps.items():
        if k == "detect":
            steps[k] = {"min_frac": step.min_frac, "n_kept": int(step.get_support().sum())}
        elif k == "scale":
            steps[k] = {"n_features": int(len(step.mean_)), "note": "mean_/scale_ stored inside the joblib pipeline"}
        elif k == "clf":
            steps[k] = {"class": type(step).__name__, "params": {p: str(v) for p, v in step.get_params().items()}}
        else:
            steps[k] = {"class": type(step).__name__}
    write_json(OUT / "final_model_metadata.json", {
        "selected_configuration": name, "trained_on": "all 83 GSE218203 TCPY donors (43 AD / 40 HC)",
        "target": {"AD": 1, "HC": 0}, "threshold": THRESHOLD,
        "tuned_hyperparameters_full_data": {k: str(v) for k, v in params.items()}, "inner_cv_auc_full_data_tuning": inner_auc,
        "pipeline_steps": steps, "n_features_used": int(len(w)),
        "input_columns": "circRNA columns = GSE218203 Original_ID (hg19) from the cleaned log2-RPM matrix (samples as rows); covariate columns as in 07_ml_nested_cv.build_inputs",
        "performance_estimate": "see model_comparison.csv (nested CV). The full-data model itself is untested on independent data.",
        "not_for_clinical_use": True, "random_seed": SEED, "cv_seeds": CV_SEEDS,
        "versions": {"python": platform.python_version(), "sklearn": sklearn.__version__, "numpy": np.__version__,
                     "pandas": pd.__version__, "scipy": scipy.__version__, "joblib": joblib.__version__},
        "load_with": "joblib.load('final_model.joblib') with scripts/research on sys.path (ml_components)",
        "sha256_model": sha256(OUT / "final_model.joblib")})
    print(name, params, len(w))
    print(w.head(15).to_string(index=False))


if __name__ == "__main__":
    main()
