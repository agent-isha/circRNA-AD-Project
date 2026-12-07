"""Step 10: combine the limma-voom models, add a simple non-parametric check, make figures.

No new modelling decisions. The non-parametric check is a baseline: a Mann-Whitney test of
AD vs HC on the log-CPM values with no covariates. If limma-voom and this crude test disagree
strongly about a circRNA, its result depends on the model, not only on the data.

Outputs (results/differential_expression/GSE218203/):
  GSE218203_DE_combined.csv        143 circRNAs: primary + sensitivity results, detection, IDs
  de_summary.json                  counts of hits per model, concordance, precision
  fig_volcano_primary.png, fig_pvalue_histograms.png, fig_logFC_primary_vs_S1.png
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from common import INTER, ROOT, write_log  # noqa: E402

DE = ROOT / "results" / "differential_expression" / "GSE218203"
INP = INTER / "de_inputs"
MODELS = ["P", "S1", "S2", "S3"]
LABELS = {"P": "primary", "S1": "+ detection covariate (U6)", "S2": "no PCA-flagged (U7)", "S3": "no Braak-4 HC (U7)"}


def bh(p: pd.Series) -> pd.Series:
    """Benjamini-Hochberg adjusted p-values."""
    order = p.sort_values().index
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1].clip(upper=1)
    return adj.reindex(p.index)


def mann_whitney(logcpm: pd.DataFrame, is_ad: pd.Series) -> pd.DataFrame:
    rows = {cid: stats.mannwhitneyu(v[is_ad], v[~is_ad], alternative="two-sided").pvalue for cid, v in logcpm.iterrows()}
    out = pd.DataFrame({"MW_P": pd.Series(rows)})
    out["MW_adjP"] = bh(out["MW_P"])
    return out


def load_models() -> pd.DataFrame:
    parts = []
    for m in MODELS:
        d = pd.read_csv(DE / f"DE_{m}.csv", index_col="circRNA")
        cols = {"logFC": "logFC", "CI.L": "CI_low", "CI.R": "CI_high", "P.Value": "P", "adj.P.Val": "FDR"}
        if m == "P":
            cols["AveExpr"] = "AveExpr_logCPM"
        parts.append(d[list(cols)].rename(columns={k: f"{v}_{m}" if k != "AveExpr" else v for k, v in cols.items()}))
    return pd.concat(parts, axis=1)


def figures(t: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6, 5))
    sig = t["P_P"] < 0.05
    ax.scatter(t["logFC_P"], -np.log10(t["P_P"]), s=14, c=np.where(sig, "#c0392b", "#7f8c8d"))
    ax.axhline(-np.log10(0.05), ls="--", lw=0.8, c="k")
    for cid in t.index[sig]:
        ax.annotate(t.at[cid, "Host_Gene_hg38_Ensembl"] or cid, (t.at[cid, "logFC_P"], -np.log10(t.at[cid, "P_P"])),
                    fontsize=6, xytext=(2, 2), textcoords="offset points")
    ax.set(xlabel="log2 fold change, AD vs HC", ylabel="-log10 p (nominal)",
           title=f"GSE218203 TCPY, primary model: 0 circRNAs at FDR<0.05 (n={len(t)} tested)")
    ax.title.set_fontsize(9)
    fig.tight_layout()
    fig.savefig(DE / "fig_volcano_primary.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(13, 3), sharey=True)
    for ax, m in zip(axes, MODELS):
        ax.hist(t[f"P_{m}"], bins=20, range=(0, 1), color="#34495e")
        ax.axhline(len(t) / 20, ls="--", c="#c0392b", lw=0.8)
        ax.set(title=f"{m}: {LABELS[m]}", xlabel="p-value")
        ax.title.set_fontsize(8)
    axes[0].set_ylabel("circRNAs (dashed = uniform)")
    fig.tight_layout()
    fig.savefig(DE / "fig_pvalue_histograms.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(t["logFC_P"], t["logFC_S1"], s=12, c="#2c3e50")
    lim = [min(t["logFC_P"].min(), t["logFC_S1"].min()) - 0.1, max(t["logFC_P"].max(), t["logFC_S1"].max()) + 0.1]
    ax.plot(lim, lim, ls="--", c="#c0392b", lw=0.8)
    ax.set(xlabel="log2FC primary", ylabel="log2FC + detection covariate (S1)", title="Effect of the U6 covariate")
    fig.tight_layout()
    fig.savefig(DE / "fig_logFC_primary_vs_S1.png", dpi=150)
    plt.close(fig)


def main() -> None:
    counts = pd.read_csv(INP / "counts_testable.csv", index_col=0)
    samples = pd.read_csv(INP / "samples.csv", index_col=0)
    feats = pd.read_csv(INP / "features.csv", index_col=0, keep_default_na=False)
    is_ad = (samples["Diagnosis"] == "AD").to_numpy()
    logcpm = np.log2((counts + 0.5) / (samples["lib_size"] + 1) * 1e6)

    t = feats.join(load_models())
    t["Detected_frac_AD"] = (counts.loc[:, is_ad] > 0).mean(axis=1).round(3)
    t["Detected_frac_HC"] = (counts.loc[:, ~is_ad] > 0).mean(axis=1).round(3)
    t["Total_reads"] = counts.sum(axis=1)
    t = t.join(mann_whitney(logcpm, pd.Series(is_ad, index=samples.index)))
    t["Same_direction_all_models"] = np.sign(t[[f"logFC_{m}" for m in MODELS]]).nunique(axis=1).eq(1)
    t = t.sort_values("P_P")
    t.index.name = "Original_ID_hg19"
    t.to_csv(DE / "GSE218203_DE_combined.csv")
    figures(t)

    nominal_hits = t.index[t["P_P"] < 0.05]
    summary = {
        "tested_circRNAs": len(t), "samples_primary": int(len(samples)),
        "model_formula_primary": "~ Diagnosis + Age + Sex + log2PMI + RIN + Batch (limma-voom, lib.size = total mapped reads)",
        "hits": {m: {"FDR<0.05": int((t[f"FDR_{m}"] < 0.05).sum()), "FDR<0.10": int((t[f"FDR_{m}"] < 0.10).sum()),
                     "nominal_p<0.05": int((t[f"P_{m}"] < 0.05).sum())} for m in MODELS},
        "expected_nominal_p<0.05_under_null": round(0.05 * len(t), 1),
        "mann_whitney_baseline": {"FDR<0.05": int((t["MW_adjP"] < 0.05).sum()), "nominal_p<0.05": int((t["MW_P"] < 0.05).sum()),
                                  "overlap_with_primary_nominal": int((t.loc[nominal_hits, "MW_P"] < 0.05).sum())},
        "share_logFC_negative": {m: round(float((t[f"logFC_{m}"] < 0).mean()), 3) for m in MODELS},
        "median_logFC": {m: round(float(t[f"logFC_{m}"].median()), 3) for m in MODELS},
        "spearman_logFC_P_vs": {m: round(float(stats.spearmanr(t["logFC_P"], t[f"logFC_{m}"])[0]), 3) for m in MODELS[1:]},
        "primary_nominal_hits_same_direction_all_models": int(t.loc[nominal_hits, "Same_direction_all_models"].sum()),
        "primary_nominal_hits_p<0.05_in_all_models": int((t.loc[nominal_hits, [f"P_{m}" for m in MODELS]] < 0.05).all(axis=1).sum()),
        "median_95CI_width_log2FC_primary": round(float((t["CI_high_P"] - t["CI_low_P"]).median()), 3),
        "S1_FDR<0.05": t.index[t["FDR_S1"] < 0.05].tolist(),
    }
    (DE / "de_summary.json").write_text(json.dumps(summary, indent=2))
    write_log("10_summarize_de", [{
        "step": "DE summary", "operation": "combine limma-voom models P,S1,S2,S3 + Mann-Whitney baseline",
        "input": "DE_*.csv", "output": "GSE218203_DE_combined.csv", "samples_before": len(samples),
        "samples_after": len(samples), "features_before": len(t), "features_after": len(t),
        "details": f"primary FDR<0.05: {summary['hits']['P']['FDR<0.05']}"}])
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
