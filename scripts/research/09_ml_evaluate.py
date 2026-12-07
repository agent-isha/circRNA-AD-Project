"""09: metrics, uncertainty, stability, confounding checks, model selection and figures.

All metrics come from OUTER-fold out-of-fold predictions (never training predictions).
Threshold fixed in advance: probability 0.5 (decision value 0 for SVMs).
Per configuration: metrics for each of the 5 outer seeds -> mean and SD; fold-level AUC SD;
stratified bootstrap 95% CI (seed 0 predictions) for ROC-AUC and balanced accuracy; paired
bootstrap of the AUC difference against the clinical-covariate baseline and the dummy.

Model-selection rule (stated before results were inspected):
  1. Eligible: circRNA-containing configurations.
  2. Take the highest mean ROC-AUC; every eligible configuration within 0.02 of it is "tied".
  3. Among tied configurations prefer the simplest (linear < SVM-RBF < tree ensembles; then fewer
     features), then the higher selection stability.
  4. The choice is labelled "better than baseline" only if the paired bootstrap 95% CI of
     (AUC - covariate-only AUC) excludes 0. Choosing among many configurations with the same
     outer folds makes the winner's estimate optimistic; this is reported.
"""

from __future__ import annotations

import itertools
import pickle

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.calibration import calibration_curve  # noqa: E402
from sklearn.metrics import (average_precision_score, balanced_accuracy_score, confusion_matrix,  # noqa: E402
                             f1_score, precision_recall_curve, precision_score, recall_score, roc_auc_score, roc_curve)

from research_common import FIG, FSEL, ML, SEED, WORK, ensure_dirs, load_218, write_json  # noqa: E402

N_BOOT = 2000
COMPLEXITY = {"LR": 1, "FS": 1, "Panel": 1, "CircRNA": 1, "SVM_linear": 2, "SVM_RBF": 3, "RandomForest": 4, "GradientBoosting": 5}


def load_results() -> dict:
    out = {}
    for p in sorted((WORK / "ml").glob("*.pkl")):
        with open(p, "rb") as fh:
            r = pickle.load(fh)
        out[r["name"]] = r
    return out


def metrics(y, score, pred) -> dict:
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    return {"Accuracy": (tp + tn) / len(y), "Balanced_accuracy": balanced_accuracy_score(y, pred),
            "Precision": precision_score(y, pred, zero_division=0), "Recall": recall_score(y, pred),
            "Sensitivity": tp / (tp + fn), "Specificity": tn / (tn + fp), "F1": f1_score(y, pred, zero_division=0),
            "ROC_AUC": roc_auc_score(y, score), "PR_AUC": average_precision_score(y, score),
            "TP": tp, "TN": tn, "FP": fp, "FN": fn}


def boot_ci(y, score, pred, rng) -> dict:
    idx1, idx0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    auc, bacc = [], []
    for _ in range(N_BOOT):
        b = np.concatenate([rng.choice(idx1, len(idx1)), rng.choice(idx0, len(idx0))])
        auc.append(roc_auc_score(y[b], score[b]))
        bacc.append(balanced_accuracy_score(y[b], pred[b]))
    return {"ROC_AUC_CI95": np.quantile(auc, [0.025, 0.975]).round(3).tolist(),
            "Balanced_accuracy_CI95": np.quantile(bacc, [0.025, 0.975]).round(3).tolist()}


def paired_diff(y, s1, s2, rng) -> list:
    idx1, idx0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    d = []
    for _ in range(N_BOOT):
        b = np.concatenate([rng.choice(idx1, len(idx1)), rng.choice(idx0, len(idx0))])
        d.append(roc_auc_score(y[b], s1[b]) - roc_auc_score(y[b], s2[b]))
    return np.quantile(d, [0.025, 0.975]).round(3).tolist()


def stability(r: dict) -> tuple[float, int, pd.Series]:
    sets = [frozenset(f["selected"]) for s in r["seeds"].values() for f in s["folds"]]
    sets = [s for s in sets if s]
    if not sets:
        return np.nan, 0, pd.Series(dtype=float)
    jac = [len(a & b) / len(a | b) for a, b in itertools.combinations(sets, 2)]
    freq = pd.Series([f for s in sets for f in s]).value_counts() / len(sets)
    return float(np.mean(jac)), int(np.median([len(s) for s in sets])), freq


def complexity(name: str) -> int:
    for k, v in COMPLEXITY.items():
        if name.startswith(k):
            return v
    return 1


def confusion_figure(name, y, pred) -> None:
    cm = confusion_matrix(y, pred, labels=[0, 1])
    norm = cm / cm.sum(axis=1, keepdims=True)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6))
    for ax, mat, title, fmt in ((axes[0], cm, "counts", "d"), (axes[1], norm * 100, "row %", ".1f")):
        ax.imshow(mat, cmap="Blues", vmin=0)
        for i in range(2):
            for j in range(2):
                ax.text(j, i, format(mat[i, j], fmt), ha="center", va="center", fontsize=12,
                        color="white" if mat[i, j] > mat.max() / 2 else "black")
        ax.set(xticks=[0, 1], yticks=[0, 1], xticklabels=["HC", "AD"], yticklabels=["HC", "AD"],
               xlabel="Predicted", ylabel="Actual", title=title)
    fig.suptitle(f"{name} - outer-fold predictions, seed 0, threshold 0.5", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / f"confusion_{name.split(' ')[0]}.png", dpi=140)
    plt.close(fig)


def curves(res: dict, names: list, y, fname: str, title: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for n in names:
        s = res[n]["seeds"][0]["score"]
        fpr, tpr, _ = roc_curve(y, s)
        p, r, _ = precision_recall_curve(y, s)
        axes[0].plot(fpr, tpr, label=f"{n} ({roc_auc_score(y, s):.2f})", lw=1.3)
        axes[1].plot(r, p, label=f"{n} ({average_precision_score(y, s):.2f})", lw=1.3)
    axes[0].plot([0, 1], [0, 1], "k--", lw=0.6)
    axes[1].axhline(y.mean(), c="k", ls="--", lw=0.6)
    axes[0].set(xlabel="False positive rate", ylabel="True positive rate (sensitivity)", title=f"ROC - {title}")
    axes[1].set(xlabel="Recall", ylabel="Precision", title=f"Precision-recall - {title}")
    for ax in axes:
        ax.legend(fontsize=6, loc="lower right" if ax is axes[0] else "lower left")
    fig.tight_layout()
    fig.savefig(FIG / fname, dpi=150)
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    rng = np.random.default_rng(SEED)
    res = load_results()
    X, y_s, meta = load_218()
    y = y_s.to_numpy()
    rows, per_seed = [], []
    for n, r in res.items():
        ms = []
        for seed, s in r["seeds"].items():
            m = metrics(y, s["score"], s["pred"])
            ms.append(m)
            per_seed.append({"config": n, "seed": seed, **m})
        fold_auc = [roc_auc_score(y[f["test_idx"]], r["seeds"][0]["score"][f["test_idx"]]) for f in r["seeds"][0]["folds"]
                    if len(set(y[f["test_idx"]])) == 2] if r["seeds"][0]["folds"] else []
        jac, n_feat, _ = stability(r)
        s0 = r["seeds"][0]
        row = {"config": n, "group": r["group"]}
        for k in ("ROC_AUC", "Balanced_accuracy", "Accuracy", "Precision", "Recall", "Sensitivity", "Specificity", "F1", "PR_AUC"):
            row[f"{k}_mean"] = np.mean([m[k] for m in ms])
            row[f"{k}_sd_seeds"] = np.std([m[k] for m in ms])
        row.update({"fold_AUC_sd_seed0": np.std(fold_auc) if fold_auc else np.nan, **boot_ci(y, s0["score"], s0["pred"], rng),
                    "TP_seed0": ms[0]["TP"], "TN_seed0": ms[0]["TN"], "FP_seed0": ms[0]["FP"], "FN_seed0": ms[0]["FN"],
                    "median_n_features": n_feat, "selection_stability_jaccard": jac, "complexity": complexity(n)})
        rows.append(row)
        confusion_figure(n, y, s0["pred"])
    comp = pd.DataFrame(rows).set_index("config")
    base = res["Covariates_only_LR"]["seeds"][0]["score"]
    dummy = res["Dummy_majority"]["seeds"][0]["score"]
    comp["AUC_minus_covariates_CI95"] = [paired_diff(y, res[n]["seeds"][0]["score"], base, rng) for n in comp.index]
    comp["AUC_minus_dummy_CI95"] = [paired_diff(y, res[n]["seeds"][0]["score"], dummy, rng) for n in comp.index]
    comp["beats_covariate_baseline"] = [ci[0] > 0 for ci in comp["AUC_minus_covariates_CI95"]]
    comp = comp.sort_values("ROC_AUC_mean", ascending=False)

    eligible = comp[comp["group"].str.startswith(("A:", "FS:", "C:"))]
    best_auc = eligible["ROC_AUC_mean"].max()
    tied = eligible[eligible["ROC_AUC_mean"] >= best_auc - 0.02].copy()
    tied["nf"] = tied["median_n_features"].replace(0, 10 ** 6)
    tied = tied.sort_values(["complexity", "nf", "selection_stability_jaccard", "ROC_AUC_mean"],
                            ascending=[True, True, False, False])
    chosen = tied.index[0]
    comp["selected_model"] = comp.index == chosen
    comp.to_csv(ML / "model_comparison.csv")
    pd.DataFrame(per_seed).to_csv(ML / "nested_cv_metrics_per_seed.csv", index=False)

    # out-of-fold predictions for every configuration and seed
    oof = []
    for n, r in res.items():
        for seed, s in r["seeds"].items():
            oof.append(pd.DataFrame({"Sample_ID": r["sample_ids"], "config": n, "seed": seed, "y_true": y,
                                     "score": s["score"], "pred": s["pred"]}))
    pd.concat(oof).to_csv(ML / "out_of_fold_predictions.csv", index=False)

    # per-fold tuned hyperparameters and selected features
    fold_rows, freq_tables = [], {}
    for n, r in res.items():
        for seed, s in r["seeds"].items():
            for f in s["folds"]:
                fold_rows.append({"config": n, "seed": seed, "fold": f["fold"], "inner_AUC": f["inner_auc"],
                                  "best_params": str(f["best_params"]), "n_selected": len(f["selected"]),
                                  "selected": ";".join(f["selected"]) if len(f["selected"]) <= 200 else f"{len(f['selected'])} features"})
        jac, _, freq = stability(r)
        if len(freq) and (n.startswith("FS_") or n in ("LR_L1_all", "LR_ElasticNet_all")):
            freq_tables[n] = freq
    pd.DataFrame(fold_rows).to_csv(ML / "nested_cv_fold_details.csv", index=False)
    freq_df = pd.DataFrame(freq_tables).fillna(0)
    ann = pd.read_csv(ML.parent.parent / "final_cleaned_datasets" / "GSE218203" / "GSE218203_circRNA_annotations.csv",
                      keep_default_na=False).set_index("Original_ID")
    freq_df.insert(0, "Host_gene", [ann.at[i, "Host_Gene_hg19_RefSeq"] if i in ann.index else "" for i in freq_df.index])
    freq_df.insert(1, "hg38_ID", [ann.at[i, "hg38_ID"] if i in ann.index else "" for i in freq_df.index])
    freq_df.sort_values(freq_df.columns[2:].tolist(), ascending=False).to_csv(FSEL / "feature_selection_frequency.csv")
    fs = comp[comp["group"].str.startswith("FS:") | (comp.index == "LR_L2_all [PRIMARY]") | comp.index.isin(["LR_L1_all", "LR_ElasticNet_all"])]
    fs[["group", "ROC_AUC_mean", "ROC_AUC_sd_seeds", "Balanced_accuracy_mean", "Sensitivity_mean", "Specificity_mean",
        "median_n_features", "selection_stability_jaccard", "ROC_AUC_CI95", "AUC_minus_covariates_CI95"]].to_csv(FSEL / "feature_selection_comparison.csv")

    # confounding: does the chosen model's out-of-fold score track covariates within each class?
    s0 = pd.Series(res[chosen]["seeds"][0]["score"], index=res[chosen]["sample_ids"])
    covs = pd.DataFrame({"Age": meta["Age"], "PMI_hours": meta["PMI_hours"], "RIN": meta["RIN"],
                         "log2Detected": np.log2(X.gt(X.min(axis=1), axis=0).sum(axis=1)),
                         "log2MappedReads": np.log2(meta["Total_mapped_reads"])})
    conf_rows = []
    for c in covs.columns:
        for cls, lab in ((1, "AD"), (0, "HC")):
            msk = y == cls
            rho, p = stats.spearmanr(s0[msk], covs[c][msk])
            conf_rows.append({"model": chosen, "covariate": c, "within_class": lab, "spearman_rho": rho, "p_value": p})
    for lab, msk in (("AD", y == 1), ("HC", y == 0)):
        b = meta["Batch"].astype(str)[msk]
        p = stats.mannwhitneyu(s0[msk][b == "10"], s0[msk][b == "11"]).pvalue
        conf_rows.append({"model": chosen, "covariate": "Batch (10 vs 11)", "within_class": lab, "spearman_rho": np.nan, "p_value": p})
    pd.DataFrame(conf_rows).to_csv(ML / "score_vs_covariates_within_class.csv", index=False)

    # ---- figures
    circ_models = [n for n in comp.index if comp.at[n, "group"].startswith("A:")] + ["Covariates_only_LR", "Dummy_majority"]
    curves(res, circ_models, y, "roc_pr_models.png", "classifiers (seed 0)")
    fs_models = list(fs.index) + ["Covariates_only_LR", "CircRNA_plus_covariates_LR", "Panel_plus_covariates_LR", "Technical_only_LR"]
    curves(res, fs_models, y, "roc_pr_feature_selection.png", "feature selection & covariates (seed 0)")
    fig, ax = plt.subplots(figsize=(12, 5.5))
    order = comp.index
    xx = np.arange(len(order))
    for i, (k, col) in enumerate((("ROC_AUC", "#2c3e50"), ("Balanced_accuracy", "#2980b9"), ("Sensitivity", "#c0392b"), ("Specificity", "#27ae60"))):
        ax.bar(xx + (i - 1.5) * 0.2, comp[f"{k}_mean"], 0.2, yerr=comp[f"{k}_sd_seeds"], label=k, color=col, capsize=2)
    ax.axhline(0.5, c="k", ls="--", lw=0.6)
    ax.set_xticks(xx, [o.replace("_", " ") for o in order], rotation=60, ha="right", fontsize=7)
    ax.set(ylim=(0, 1), title="Nested CV performance (mean +/- SD over 5 outer seeds)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "model_performance_comparison.png", dpi=150)
    plt.close(fig)
    if len(freq_df):
        top = freq_df.iloc[:, 2:].max(axis=1).sort_values(ascending=False).head(25).index
        fig, axes = plt.subplots(1, 2, figsize=(14, 7), gridspec_kw={"width_ratios": [3, 1]})
        mat = freq_df.loc[top].iloc[:, 2:]
        im = axes[0].imshow(mat.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
        axes[0].set_yticks(range(len(top)), [f"{freq_df.at[t, 'Host_gene']} | {t}" for t in top], fontsize=6)
        axes[0].set_xticks(range(mat.shape[1]), mat.columns, rotation=45, ha="right", fontsize=7)
        axes[0].set_title("Selection frequency across 25 outer-fold fits")
        fig.colorbar(im, ax=axes[0], fraction=0.03)
        jj = comp.loc[mat.columns, "selection_stability_jaccard"]
        axes[1].barh(range(len(jj)), jj.values, color="#7f8c8d")
        axes[1].set_yticks(range(len(jj)), jj.index, fontsize=7)
        axes[1].set(xlabel="mean pairwise Jaccard", title="Panel stability", xlim=(0, 1))
        fig.tight_layout()
        fig.savefig(FIG / "feature_selection_stability.png", dpi=150)
        fig.savefig(FSEL / "figures" / "feature_selection_stability.png", dpi=150)
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(5.5, 5))
    for n in dict.fromkeys([chosen, "LR_L2_all [PRIMARY]", "Covariates_only_LR", "FS_candidate_panel_LR"]):
        s = res[n]["seeds"][0]["score"]
        if s.min() >= 0 and s.max() <= 1:
            pt, pp = calibration_curve(y, s, n_bins=5, strategy="quantile")
            ax.plot(pp, pt, "o-", label=n, lw=1.2)
    ax.plot([0, 1], [0, 1], "k--", lw=0.6)
    ax.set(xlabel="Predicted probability of AD", ylabel="Observed fraction AD", title="Calibration (outer folds, seed 0)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "calibration.png", dpi=150)
    plt.close(fig)

    write_json(ML / "model_selection.json", {
        "rule": __doc__.split("Model-selection rule")[1].strip(), "best_mean_auc": best_auc,
        "tied_within_0.02": tied.index.tolist(), "selected": chosen,
        "selected_metrics": comp.loc[chosen].to_dict(), "primary_prespecified": "LR_L2_all [PRIMARY]",
        "primary_metrics": comp.loc["LR_L2_all [PRIMARY]"].to_dict()})
    cols = ["group", "ROC_AUC_mean", "ROC_AUC_sd_seeds", "ROC_AUC_CI95", "Balanced_accuracy_mean", "Sensitivity_mean",
            "Specificity_mean", "PR_AUC_mean", "median_n_features", "selection_stability_jaccard", "AUC_minus_covariates_CI95"]
    with pd.option_context("display.width", 250, "display.max_colwidth", 30):
        print(comp[cols].round(3).to_string())
    print("tied:", tied.index.tolist(), "\nselected:", chosen)


if __name__ == "__main__":
    main()
