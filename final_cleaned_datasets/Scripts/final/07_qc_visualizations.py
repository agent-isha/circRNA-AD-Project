"""07: QC figures for GSE339279 (both label versions). GSE218203 figures come from its QC step
(scripts/GSE218203/04_quality_control.py) and are copied by script 05.

Figures (final_cleaned_datasets/GSE339279/qc_figures_and_tables/):
  fig1_depth_and_detection.png      reads and detected circRNAs per sample, by group in A and B
  fig2_sample_correlation.png       Spearman correlation heatmap (commonly detected circRNAs)
  fig3_pca_by_group_and_batch.png   PC1/PC2 coloured by diagnosis and batch, versions A and B
  fig4_expression_distributions.png per-sample log2 distributions and value histogram
  fig5_feature_detection.png        per-circRNA detection rate and single-sample dominance
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

from final_common import OUT_339, ensure_dirs, load_fpb_339, recover_counts  # noqa: E402

FIG = OUT_339 / "qc_figures_and_tables"
GROUP_COLORS = {"AD": "#c0392b", "Control": "#2471a3", "Other": "#7d3c98", "Missing": "#7f8c8d", "Unassigned": "#f39c12"}


def load() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    q = pd.read_csv(OUT_339 / "GSE339279_sample_QC.csv", index_col=0, dtype={"Sample_ID": str}, keep_default_na=False)
    q.index = q.index.astype(str)
    metas = {v: pd.read_csv(OUT_339 / f, index_col=0, dtype={"Sample_ID": str}, keep_default_na=False)
             for v, f in (("A", "GSE339279_metadata_original_labels.csv"), ("B", "GSE339279_metadata_proposed_corrected_labels.csv"))}
    for m in metas.values():
        m.index = m.index.astype(str)
    fq = pd.read_csv(OUT_339 / "GSE339279_feature_QC.csv", index_col=0, keep_default_na=False)
    return q, fq, metas


def fig_depth(q: pd.DataFrame, metas: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    for col, v in enumerate(("A", "B")):
        g = metas[v]["Diagnosis_group"]
        for row, metric in enumerate(("Total_BSJ_reads", "Detected_circRNAs")):
            ax = axes[row, col]
            order = [k for k in GROUP_COLORS if k in set(g)]
            sns.stripplot(x=g, y=q[metric], order=order, palette=GROUP_COLORS, ax=ax, size=4, hue=g, legend=False)
            sns.boxplot(x=g, y=q[metric], order=order, ax=ax, showfliers=False, boxprops={"facecolor": "none"})
            ax.set(xlabel="", title=f"{metric} - version {v} labels")
            ax.title.set_fontsize(9)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_depth_and_detection.png", dpi=150)
    plt.close(fig)


def fig_corr(fpb: pd.DataFrame, counts: pd.DataFrame, unit: pd.Series, metas: dict) -> None:
    common = (counts > 0).mean(axis=1) >= 0.5
    lg = np.log2((counts.loc[common] + 0.5) * unit)
    rho = lg.corr(method="spearman")
    colors = pd.DataFrame({f"version {v}": metas[v]["Diagnosis_group"].map(GROUP_COLORS) for v in ("A", "B")})
    cg = sns.clustermap(rho, cmap="viridis", col_colors=colors, xticklabels=False, yticklabels=False, figsize=(9, 9))
    cg.fig.suptitle(f"Spearman correlation, {int(common.sum())} circRNAs detected in >=50% of samples", fontsize=10)
    cg.savefig(FIG / "fig2_sample_correlation.png", dpi=120)
    plt.close(cg.fig)


def fig_pca(q: pd.DataFrame, metas: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for col, v in enumerate(("A", "B")):
        m = metas[v]
        for row, field in enumerate(("Diagnosis_group", "Batch")):
            ax = axes[row, col]
            pal = GROUP_COLORS if field == "Diagnosis_group" else None
            sns.scatterplot(x=q["PC1"], y=q["PC2"], hue=m[field].replace("", "(none)"), palette=pal, ax=ax, s=25)
            for s in q.index[q["QC_flag"] != ""]:
                ax.annotate(s, (q.at[s, "PC1"], q.at[s, "PC2"]), fontsize=6)
            ax.set(title=f"PCA coloured by {field} - version {v}")
            ax.title.set_fontsize(9)
            ax.legend(fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "fig3_pca_by_group_and_batch.png", dpi=150)
    plt.close(fig)


def fig_dist(fpb: pd.DataFrame, counts: pd.DataFrame, unit: pd.Series) -> None:
    lg = np.log2((counts + 0.5) * unit)
    order = counts.sum().sort_values().index
    fig, axes = plt.subplots(2, 1, figsize=(13, 7))
    nz = lg.where(counts > 0)
    axes[0].boxplot([nz[s].dropna() for s in order], showfliers=False)
    axes[0].set(title="log2 FPB of detected circRNAs per sample (ordered by total reads)", xticks=[])
    axes[1].hist(np.log2(fpb.values[fpb.values > 0]), bins=80, color="#34495e")
    axes[1].set(xlabel="log2 FPB (nonzero values)", ylabel="values", title=f"{(fpb.values == 0).mean():.1%} of values are 0")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_expression_distributions.png", dpi=150)
    plt.close(fig)


def fig_features(fq: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].hist(fq["Detection_frac_all128"].astype(float), bins=40, color="#34495e")
    axes[0].set(xlabel="fraction of 128 samples with >=1 read", ylabel="circRNAs", title="Detection rate per circRNA")
    axes[1].hist(fq["Max_single_sample_share"].astype(float), bins=40, color="#7f8c8d")
    axes[1].axvline(0.9, ls="--", c="#c0392b")
    axes[1].set(xlabel="largest single-sample share of reads", title="Single-sample dominance (dashed = flag)")
    fig.tight_layout()
    fig.savefig(FIG / "fig5_feature_detection.png", dpi=150)
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    q, fq, metas = load()
    fpb = load_fpb_339()
    counts, unit, _ = recover_counts(fpb)
    keep = fq.index[fq["Approved_Stage4_exclusion"].astype(str) == "False"]
    fpb, counts = fpb.loc[keep], counts.loc[keep]
    fig_depth(q, metas)
    fig_corr(fpb, counts, unit, metas)
    fig_pca(q, metas)
    fig_dist(fpb, counts, unit)
    fig_features(fq)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
