"""Step 4: sample- and feature-level QC plus confounding/batch assessment for the 83 TCPY samples.

Nothing is removed here; samples and features are only flagged.

Expression scale used for exploration (PCA, correlations): voom-style log-CPM
    log2((count + 0.5) / (mapped_reads + 1) * 1e6)
computed from back-splice counts recovered exactly from RPM (verified in step 1:
count = RPM * total_mapped_reads / 1e6 is an integer for every value).

Outputs:
  data/processed/GSE218203/GSE218203_sample_QC.csv
  data/processed/GSE218203/GSE218203_feature_QC.csv
  data/intermediate/GSE218203/TCPY_backsplice_counts_recovered.csv
  results/quality_control/GSE218203/04_qc/*.png, qc_summary.json, confounding_tests.csv
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from sklearn.decomposition import PCA

from common import INTER, PROCESSED, QC, SEED, ensure_dirs, load_matrix, write_log

OUT = QC / "04_qc"
ROBUST_Z_FLAG = 3.5           # |robust z| above this is flagged (Iglewicz & Hoaglin cut-off)
PCA_MIN_DETECTION = 0.5       # PCA/correlation use circRNAs detected (>=1 read) in >=50% of samples
DX_COLORS = {"AD": "#d62728", "HC": "#1f77b4"}


def robust_z(x: pd.Series) -> pd.Series:
    mad = stats.median_abs_deviation(x, scale="normal")
    return (x - x.median()) / mad if mad > 0 else x * 0


def recover_counts(rpm: pd.DataFrame, mapped: pd.Series) -> pd.DataFrame:
    counts = rpm * mapped / 1e6
    if (counts - counts.round()).abs().max().max() > 1e-6:
        raise ValueError("RPM values are not exact integer read counts / mapped reads")
    return counts.round().astype(int)


def log_cpm(counts: pd.DataFrame, mapped: pd.Series) -> pd.DataFrame:
    return np.log2((counts + 0.5) / (mapped + 1) * 1e6)


def sample_metrics(rpm: pd.DataFrame, counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    q = pd.DataFrame(index=rpm.columns)
    q["Diagnosis"] = meta["Diagnosis"]
    q["Batch"] = meta["Batch"]
    q["Total_mapped_reads"] = meta["Total_mapped_reads"]
    q["Total_RPM"] = rpm.sum()
    q["Total_BSJ_reads"] = counts.sum()
    q["Detected_circRNAs"] = (counts > 0).sum()
    q["Zero_fraction"] = (counts == 0).mean().round(4)
    q["Median_nonzero_RPM"] = rpm.where(rpm > 0).median()
    q.index.name = "Sample_ID"
    return q


def pca_and_correlation(lc: pd.DataFrame, q: pd.DataFrame) -> tuple[pd.DataFrame, PCA, pd.DataFrame]:
    corr = lc.corr(method="spearman")
    np.fill_diagonal(corr.values, np.nan)
    q["Median_Spearman_to_others"] = corr.median()
    z = lc.sub(lc.mean(axis=1), axis=0)
    pca = PCA(n_components=10, random_state=SEED).fit(z.T)
    pcs = pd.DataFrame(pca.transform(z.T)[:, :10], index=lc.columns, columns=[f"PC{i}" for i in range(1, 11)])
    return corr, pca, pcs


def flag_outliers(q: pd.DataFrame, pcs: pd.DataFrame) -> pd.DataFrame:
    checks = {"Detected_circRNAs": "low", "Total_BSJ_reads": "both", "Median_Spearman_to_others": "low"}
    reasons = pd.Series("", index=q.index)
    for col, side in checks.items():
        z = robust_z(q[col])
        q[f"robust_z_{col}"] = z.round(2)
        hit = (z < -ROBUST_Z_FLAG) if side == "low" else (z.abs() > ROBUST_Z_FLAG)
        reasons[hit] += f"{col} robust z {side};"
    for pc in ("PC1", "PC2", "PC3"):
        z = robust_z(pcs[pc])
        q[f"robust_z_{pc}"] = z.round(2)
        reasons[z.abs() > ROBUST_Z_FLAG] += f"{pc} extreme;"
    q["QC_flag"] = reasons.str.strip(";")
    q["QC_flag_action"] = np.where(q["QC_flag"] != "", "flagged for review; retained", "")
    return q


def sex_check(counts: pd.DataFrame, ann: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """chrY non-PAR back-splice reads per sample vs recorded sex (identity check only)."""
    y_ids = ann.loc[ann["Flags"].str.contains("chrY_nonPAR"), "Original_ID"]
    s = pd.DataFrame({"Recorded_sex": meta["Sex"], "chrY_nonPAR_BSJ_reads": counts.loc[y_ids].sum()})
    s["chrY_nonPAR_reads_per_1k_BSJ"] = (s["chrY_nonPAR_BSJ_reads"] / counts.sum() * 1e3).round(3)
    return s


def confounding_tests(meta: pd.DataFrame, q: pd.DataFrame) -> pd.DataFrame:
    d = meta.join(q[["Total_BSJ_reads", "Detected_circRNAs", "Median_Spearman_to_others"]])
    ad, hc = d[d["Diagnosis"] == "AD"], d[d["Diagnosis"] == "HC"]
    rows = []
    for col in ["Age", "PMI_hours", "RIN", "Total_mapped_reads", "Total_BSJ_reads", "Detected_circRNAs",
                "Pct_back_spliced_reads", "Pct_uniquely_mapped", "Median_Spearman_to_others", "Braak_Stage"]:
        a, h = ad[col].dropna(), hc[col].dropna()
        rows.append({"variable": col, "test": "Mann-Whitney U (two-sided)",
                     "AD_median": a.median(), "AD_IQR": f"{a.quantile(.25):.3g}-{a.quantile(.75):.3g}", "AD_n": len(a),
                     "HC_median": h.median(), "HC_IQR": f"{h.quantile(.25):.3g}-{h.quantile(.75):.3g}", "HC_n": len(h),
                     "p_value": stats.mannwhitneyu(a, h).pvalue,
                     "note": "defines diagnosis (not a confounder)" if col == "Braak_Stage" else ""})
    for col in ["Sex", "Batch"]:
        tab = pd.crosstab(d["Diagnosis"], d[col])
        rows.append({"variable": col, "test": "Fisher exact (2x2)", "AD_median": None,
                     "AD_IQR": str(tab.loc["AD"].to_dict()), "AD_n": int(tab.loc["AD"].sum()),
                     "HC_median": None, "HC_IQR": str(tab.loc["HC"].to_dict()), "HC_n": int(tab.loc["HC"].sum()),
                     "p_value": stats.fisher_exact(tab.values)[1], "note": ""})
    return pd.DataFrame(rows)


def batch_tests(meta: pd.DataFrame, q: pd.DataFrame) -> pd.DataFrame:
    d = meta.join(q[["Total_BSJ_reads", "Detected_circRNAs"]])
    rows = []
    for col in ["RIN", "Age", "PMI_hours", "Total_mapped_reads", "Total_BSJ_reads", "Detected_circRNAs"]:
        g = [x[col].dropna() for _, x in d.groupby("Batch")]
        rows.append({"variable": col, "test": "Mann-Whitney U batch 10 vs 11",
                     "medians_by_batch": str(d.groupby("Batch")[col].median().round(3).to_dict()),
                     "p_value": stats.mannwhitneyu(*g).pvalue})
    tab = pd.crosstab(d["Batch"], d["Sex"])
    rows.append({"variable": "Sex", "test": "Fisher exact", "medians_by_batch": str(tab.to_dict()),
                 "p_value": stats.fisher_exact(tab.values)[1]})
    return pd.DataFrame(rows)


def pc_associations(pcs: pd.DataFrame, meta: pd.DataFrame, q: pd.DataFrame) -> pd.DataFrame:
    d = meta.join(q[["Total_BSJ_reads", "Detected_circRNAs"]])
    rows = []
    for pc in ["PC1", "PC2", "PC3", "PC4", "PC5"]:
        for col in ["Age", "PMI_hours", "RIN", "Total_mapped_reads", "Total_BSJ_reads", "Detected_circRNAs"]:
            r, p = stats.spearmanr(pcs[pc], d[col], nan_policy="omit")
            rows.append({"PC": pc, "covariate": col, "statistic": "Spearman rho", "value": r, "p_value": p})
        for col in ["Diagnosis", "Sex", "Batch"]:
            groups = [pcs.loc[d[col] == g, pc] for g in d[col].unique()]
            rows.append({"PC": pc, "covariate": col, "statistic": "Mann-Whitney U", "value": np.nan,
                         "p_value": stats.mannwhitneyu(*groups).pvalue})
    return pd.DataFrame(rows)


def feature_qc(rpm: pd.DataFrame, counts: pd.DataFrame, meta: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    ad = meta.index[meta["Diagnosis"] == "AD"]
    hc = meta.index[meta["Diagnosis"] == "HC"]
    f = pd.DataFrame(index=rpm.index)
    f["n_samples_detected"] = (counts > 0).sum(axis=1)
    f["detection_rate_all"] = (f["n_samples_detected"] / counts.shape[1]).round(4)
    f["detection_rate_AD"] = (counts[ad] > 0).mean(axis=1).round(4)
    f["detection_rate_HC"] = (counts[hc] > 0).mean(axis=1).round(4)
    f["total_BSJ_reads"] = counts.sum(axis=1)
    f["n_samples_ge_2_reads"] = (counts >= 2).sum(axis=1)
    f["mean_RPM"] = rpm.mean(axis=1)
    f["median_RPM"] = rpm.median(axis=1)
    f["max_RPM"] = rpm.max(axis=1)
    f["max_sample_share_of_reads"] = (counts.max(axis=1) / f["total_BSJ_reads"].replace(0, np.nan)).round(3)
    f["missing_values"] = rpm.isna().sum(axis=1)
    hi = np.log10(f["max_RPM"].where(f["max_RPM"] > 0))
    f["flag_all_zero_in_TCPY"] = f["n_samples_detected"] == 0
    f["flag_single_sample"] = f["n_samples_detected"] == 1
    f["flag_single_sample_dominates"] = (f["max_sample_share_of_reads"] >= 0.9) & (f["n_samples_detected"] >= 2)
    f["flag_extreme_max_RPM"] = hi > hi.median() + ROBUST_Z_FLAG * stats.median_abs_deviation(hi.dropna(), scale="normal")
    f = f.join(ann.set_index("Original_ID")[["Chromosome", "Strand", "Host_Gene", "Annotation_Status", "Flags"]])
    f.index.name = "Original_ID"
    return f


def plots(q, lc, corr, pcs, pca, meta, sex, f) -> None:
    order = q.sort_values(["Diagnosis", "Batch"]).index
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    for a, col in zip(ax, ["Total_mapped_reads", "Total_BSJ_reads", "Detected_circRNAs", "Median_Spearman_to_others"]):
        sns.boxplot(data=q, x="Diagnosis", y=col, ax=a, color="#dddddd")
        sns.stripplot(data=q, x="Diagnosis", y=col, hue="Batch", ax=a, size=4)
        a.set_title(col)
    fig.tight_layout(); fig.savefig(OUT / "fig1_sample_qc_by_diagnosis.png", dpi=150); plt.close(fig)

    lut = q["Diagnosis"].map(DX_COLORS)
    g = sns.clustermap(corr.fillna(1), cmap="viridis", row_colors=lut, col_colors=lut, xticklabels=False,
                       yticklabels=False, figsize=(9, 9))
    g.fig.suptitle("Spearman correlation of log-CPM (red AD, blue HC)", y=1.02)
    g.savefig(OUT / "fig2_sample_correlation_clustermap.png", dpi=130); plt.close(g.fig)

    d = pcs.join(meta[["Diagnosis", "Batch", "RIN", "Sex"]])
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.5))
    ev = pca.explained_variance_ratio_
    for a, col in zip(ax, ["Diagnosis", "Batch", "Sex", "RIN"]):
        if col == "RIN":
            sc = a.scatter(d.PC1, d.PC2, c=d.RIN, cmap="coolwarm", s=25); fig.colorbar(sc, ax=a)
        else:
            sns.scatterplot(data=d, x="PC1", y="PC2", hue=col, ax=a, s=35)
        a.set_xlabel(f"PC1 ({ev[0]:.1%})"); a.set_ylabel(f"PC2 ({ev[1]:.1%})"); a.set_title(f"PCA coloured by {col}")
    fig.tight_layout(); fig.savefig(OUT / "fig3_pca.png", dpi=150); plt.close(fig)

    cov = meta.join(q[["Total_BSJ_reads"]])
    fig, ax = plt.subplots(1, 5, figsize=(20, 4))
    for a, col in zip(ax, ["Age", "PMI_hours", "RIN", "Braak_Stage", "Total_mapped_reads"]):
        sns.boxplot(data=cov, x="Diagnosis", y=col, ax=a, color="#dddddd")
        sns.stripplot(data=cov, x="Diagnosis", y=col, ax=a, size=4, color="k")
        a.set_title(col)
    fig.tight_layout(); fig.savefig(OUT / "fig4_covariates_by_diagnosis.png", dpi=150); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4))
    ax[0].hist(f["detection_rate_all"], bins=50); ax[0].set_xlabel("fraction of 83 samples with >= 1 read")
    ax[0].set_ylabel("circRNAs"); ax[0].set_title("Feature detection rate")
    ax[1].hist(np.log10(f.loc[f.max_RPM > 0, "max_RPM"]), bins=60); ax[1].set_xlabel("log10(max RPM)"); ax[1].set_title("Feature max RPM")
    sns.stripplot(data=sex.reset_index(), x="Recorded_sex", y="chrY_nonPAR_reads_per_1k_BSJ", ax=ax[2])
    ax[2].set_title("Sex check: chrY non-PAR circRNA reads")
    fig.tight_layout(); fig.savefig(OUT / "fig5_feature_qc_and_sex_check.png", dpi=150); plt.close(fig)

    fig, ax = plt.subplots(figsize=(16, 4))
    ax.boxplot(lc[order].where(lc[order] > lc[order].min().min()).apply(lambda c: c.dropna()).values
               if False else [lc[s][lc[s] > np.log2(0.5 / (meta.loc[s, "Total_mapped_reads"] + 1) * 1e6) + 1e-9] for s in order],
               showfliers=False)
    ax.set_xticks(range(1, len(order) + 1), [f"{s.split('_')[0]}|{meta.loc[s, 'Batch']}" for s in order], rotation=90, fontsize=5)
    ax.set_ylabel("log-CPM of detected circRNAs"); ax.set_title("Per-sample distribution of detected circRNAs (sorted by diagnosis, batch)")
    fig.tight_layout(); fig.savefig(OUT / "fig6_per_sample_distribution.png", dpi=150); plt.close(fig)


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(PROCESSED / "GSE218203_sample_metadata.csv", index_col=0, dtype={"Batch": str})
    ann = pd.read_csv(PROCESSED / "GSE218203_circRNA_annotations.csv", keep_default_na=False)
    rpm = load_matrix()[meta.index]
    mapped = meta["Total_mapped_reads"]
    counts = recover_counts(rpm, mapped)
    counts.to_csv(INTER / "TCPY_backsplice_counts_recovered.csv")

    q = sample_metrics(rpm, counts, meta)
    keep_pca = (counts > 0).mean(axis=1) >= PCA_MIN_DETECTION
    lc = log_cpm(counts.loc[keep_pca], mapped)
    corr, pca, pcs = pca_and_correlation(lc, q)
    q = flag_outliers(q, pcs)
    q = q.join(pcs[["PC1", "PC2", "PC3"]].round(3))
    sex = sex_check(counts, ann, meta)
    q = q.join(sex[["chrY_nonPAR_BSJ_reads", "chrY_nonPAR_reads_per_1k_BSJ"]])
    q.to_csv(PROCESSED / "GSE218203_sample_QC.csv")

    conf = confounding_tests(meta, q)
    conf.to_csv(OUT / "confounding_tests.csv", index=False)
    bt = batch_tests(meta, q)
    bt.to_csv(OUT / "batch_tests.csv", index=False)
    pa = pc_associations(pcs, meta, q)
    pa.to_csv(OUT / "pc_covariate_associations.csv", index=False)
    f = feature_qc(rpm, counts, meta, ann)
    f.to_csv(PROCESSED / "GSE218203_feature_QC.csv")
    plots(q, lc, corr, pcs, pca, meta, sex, f)

    braak4 = meta[(meta["Diagnosis"] == "HC") & (meta["Braak_Stage"] >= 4)]
    summary = {
        "samples": int(q.shape[0]), "features": int(f.shape[0]),
        "counts_recovered_exactly": True,
        "features_used_for_PCA_correlation": int(keep_pca.sum()),
        "pca_explained_variance_PC1_5": [round(float(v), 4) for v in pca.explained_variance_ratio_[:5]],
        "flagged_samples": q.loc[q["QC_flag"] != "", ["Diagnosis", "Batch", "QC_flag"]].to_dict(orient="index"),
        "sample_metric_ranges": q[["Total_mapped_reads", "Total_BSJ_reads", "Detected_circRNAs", "Zero_fraction",
                                   "Median_Spearman_to_others"]].describe().round(3).to_dict(),
        "sex_check": sex.groupby("Recorded_sex")["chrY_nonPAR_reads_per_1k_BSJ"].describe().round(3).to_dict(orient="index"),
        "sex_check_discordant_candidates": sex[((sex.Recorded_sex == "F") & (sex.chrY_nonPAR_BSJ_reads > 0)) |
                                               ((sex.Recorded_sex == "M") & (sex.chrY_nonPAR_BSJ_reads == 0))].to_dict(orient="index"),
        "HC_with_Braak_ge_4": braak4[["Donor_ID", "Braak_Stage", "Age", "Sex", "RIN", "Batch"]].to_dict(orient="index"),
        "feature_flags": {c: int(f[c].sum()) for c in f.columns if c.startswith("flag_")},
        "feature_detection": {"detected_in_>=1": int((f.n_samples_detected >= 1).sum()),
                              "detected_in_>=10%": int((f.detection_rate_all >= 0.1).sum()),
                              "detected_in_>=25%": int((f.detection_rate_all >= 0.25).sum()),
                              "detected_in_>=50%": int((f.detection_rate_all >= 0.5).sum()),
                              "detected_in_>=90%": int((f.detection_rate_all >= 0.9).sum())},
        "overall_zero_fraction_TCPY": round(float((counts == 0).to_numpy().mean()), 4),
        "confounding_p_values": conf.set_index("variable")["p_value"].round(4).to_dict(),
        "top_pc_associations_p<0.01": pa[pa.p_value < 0.01].round(4).to_dict(orient="records"),
    }
    (OUT / "qc_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    write_log("04_quality_control", [{
        "step": "QC", "operation": "sample/feature QC metrics, PCA, outlier flags, sex check, confounding tests; nothing removed",
        "input": "RPM matrix (83 TCPY) + metadata + annotations", "output": "GSE218203_sample_QC.csv; GSE218203_feature_QC.csv",
        "samples_before": q.shape[0], "samples_after": q.shape[0], "features_before": f.shape[0], "features_after": f.shape[0],
        "details": f"flagged samples: {int((q.QC_flag != '').sum())}; counts recovered exactly"}])
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
