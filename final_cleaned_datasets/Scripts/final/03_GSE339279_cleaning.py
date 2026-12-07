"""03: GSE339279 expression cleaning and QC (both label versions).

Measurement: FPB from CIRCexplorer3/CLEAR (GEO: "circular RNA FPB values"). CLEAR's FPB is
back-splice fragments per billion mapped bases. Verified empirically: within each sample every
value is a whole-number multiple of the smallest nonzero value, so FPB = reads x FPB_per_read,
and integer back-splice counts are recovered exactly (count = FPB / FPB_per_read).

Cleaning applied (and only this):
  1. Features: remove the 63 circRNAs approved for exclusion in Stage 4 (46 on alternative-
     haplotype contigs, 17 on chrY). Same set for both versions.
  2. Samples: keep each version's AD-vs-Control cohort (A: 123, B: 112); others listed in
     GSE339279_excluded_samples.csv.
  3. Features: remove circRNAs with zero reads in every sample of that version's cohort.
No outlier removal, no imputation (there are no missing values), no extra normalisation.

Expression files keep FPB values unchanged. Additional files (additional/):
  recovered integer counts (for count-based models; never use FPB as counts), and
  log2((count + 0.5) / mapped_bases_billions) = log2(FPB + 0.5 x FPB_per_read): a half-read
  pseudocount at each sample's own depth (same rule as approved for GSE218203).

QC (all 128 libraries; labels play no role in the metrics): detection, depth, distribution,
Spearman correlation, PCA on log2 values of commonly detected circRNAs, robust-z flags (|z| > 3.5),
and per-version confounding and batch tests.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA

from final_common import (ANNOT_339, APPROVED_FEATURE_EXCLUSIONS_339, INTER, OUT_339, ROBUST_Z_CUT, SEED, ensure_dirs,
                          load_fpb_339, log_rows, recover_counts, robust_z)

DS = "GSE339279"
LOGDIR = INTER / "GSE339279_final"
QCDIR = OUT_339 / "qc_figures_and_tables"
PSEUDOCOUNT = 0.5
VERSIONS = {"A": ("original_labels", "GSE339279_metadata_original_labels.csv"),
            "B": ("proposed_corrected_labels", "GSE339279_metadata_proposed_corrected_labels.csv")}


def log2_expr(counts: pd.DataFrame, fpb_unit: pd.Series) -> pd.DataFrame:
    return np.log2((counts + PSEUDOCOUNT) * fpb_unit)


def sample_qc(fpb: pd.DataFrame, counts: pd.DataFrame, unit: pd.Series) -> pd.DataFrame:
    q = pd.DataFrame(index=fpb.columns)
    q["Total_BSJ_reads"] = counts.sum()
    q["Mapped_bases_billions_implied"] = 1 / unit
    q["Detected_circRNAs"] = (counts > 0).sum()
    q["Zero_fraction"] = (counts == 0).mean().round(4)
    q["Median_nonzero_FPB"] = fpb.where(fpb > 0).median()
    q["Max_FPB"] = fpb.max()
    q["Top_circRNA_share_of_reads"] = (counts.max() / counts.sum()).round(4)
    common = (counts > 0).mean(axis=1) >= 0.5
    lg = log2_expr(counts.loc[common], unit)
    rho = lg.corr(method="spearman")
    q["Median_Spearman_to_others"] = rho.where(~np.eye(len(rho), dtype=bool)).median()
    z = (lg.T - lg.T.mean()) / lg.T.std().replace(0, 1)
    pca = PCA(5, random_state=SEED).fit(z)
    pcs = pca.transform(z)
    for i in range(3):
        q[f"PC{i + 1}"] = pcs[:, i]
    flags = {"low detection": robust_z(q["Detected_circRNAs"]) < -ROBUST_Z_CUT,
             "extreme total reads": robust_z(np.log2(q["Total_BSJ_reads"])).abs() > ROBUST_Z_CUT,
             "low correlation": robust_z(q["Median_Spearman_to_others"]) < -ROBUST_Z_CUT,
             **{f"PC{i} extreme": robust_z(q[f"PC{i}"]).abs() > ROBUST_Z_CUT for i in (1, 2, 3)}}
    for name, m in flags.items():
        q[f"robust_z_{name.replace(' ', '_')}"] = m
    q["QC_flag"] = [";".join(n for n, m in flags.items() if m[s]) for s in q.index]
    q["QC_action"] = np.where(q["QC_flag"] != "", "flagged for review; retained", "")
    q.index.name = "Sample_ID"
    q.attrs["pca_var"] = [round(float(v), 4) for v in pca.explained_variance_ratio_]
    q.attrs["n_pca_features"] = int(common.sum())
    return q


def feature_qc(fpb: pd.DataFrame, counts: pd.DataFrame, cohorts: dict, approved: pd.DataFrame) -> pd.DataFrame:
    f = pd.DataFrame(index=fpb.index)
    f["Detection_frac_all128"] = (counts > 0).mean(axis=1).round(4)
    for v, cols in cohorts.items():
        f[f"Detection_frac_version_{v}_cohort"] = (counts[cols] > 0).mean(axis=1).round(4)
    f["Total_reads_all128"] = counts.sum(axis=1)
    f["Mean_FPB"] = fpb.mean(axis=1)
    f["Median_FPB"] = fpb.median(axis=1)
    f["Max_FPB"] = fpb.max(axis=1)
    f["Max_single_sample_share"] = (counts.max(axis=1) / counts.sum(axis=1).replace(0, np.nan)).round(4)
    ann = pd.read_csv(ANNOT_339, keep_default_na=False).set_index("circRNA_id")
    flag_lists = {i: [] for i in f.index}
    for i in f.index[ann.loc[f.index, "on_alt_contig"].astype(str) == "True"]:
        flag_lists[i].append("alt_contig")
    for i in f.index[ann.loc[f.index, "chrom"] == "chrY"]:
        flag_lists[i].append("chrY")
    for i in f.index[ann.loc[f.index, "multi_locus_suffix"] != ""]:
        flag_lists[i].append("multi_locus_transcript_suffix")
    for i in f.index[f["Max_single_sample_share"] >= 0.9]:
        flag_lists[i].append("single_sample_dominates")
    for i in f.index[robust_z(np.log2(f["Max_FPB"])) > ROBUST_Z_CUT]:
        flag_lists[i].append("extreme_max_FPB")
    f["Flags"] = [";".join(flag_lists[i]) for i in f.index]
    f["Approved_Stage4_exclusion"] = f.index.isin(approved.index)
    f.index.name = "circRNA_id"
    return f


def confounding(meta: pd.DataFrame, q: pd.DataFrame, v: str) -> pd.DataFrame:
    m = meta[meta["Included_in_AD_vs_Control"]].join(q[["Total_BSJ_reads", "Detected_circRNAs", "PC1", "PC2", "PC3"]],
                                                      rsuffix="_qc")
    ad, hc = m[m["Diagnosis_group"] == "AD"], m[m["Diagnosis_group"] == "Control"]
    rows = []
    for col in ("Age_numeric_capped", "RQN", "Total_BSJ_reads", "Detected_circRNAs", "PC1", "PC2", "PC3"):
        p = stats.mannwhitneyu(ad[col].dropna(), hc[col].dropna()).pvalue
        rows.append({"version": v, "test": f"{col}: AD vs Control (Mann-Whitney)", "AD_median": ad[col].median(),
                     "Control_median": hc[col].median(), "p_value": p})
    for col in ("Sex", "Age_90plus"):
        tab = pd.crosstab(m["Diagnosis_group"], m[col])
        p = stats.fisher_exact(tab.values).pvalue if tab.shape == (2, 2) else np.nan
        rows.append({"version": v, "test": f"{col}: AD vs Control (Fisher)", "AD_median": str(tab.loc["AD"].to_dict()),
                     "Control_median": str(tab.loc["Control"].to_dict()), "p_value": p})
    tab = pd.crosstab(m["Batch"], m["Diagnosis_group"])
    rows.append({"version": v, "test": "Batch x diagnosis (chi-square)", "AD_median": str(tab["AD"].to_dict()),
                 "Control_median": str(tab["Control"].to_dict()), "p_value": stats.chi2_contingency(tab.values)[1]})
    for col in ("PC1", "PC2", "PC3", "Detected_circRNAs", "Total_BSJ_reads"):
        groups = [g[col].values for _, g in m.groupby("Batch") if len(g) >= 2]
        rows.append({"version": v, "test": f"{col} by batch (Kruskal-Wallis)", "AD_median": "", "Control_median": "",
                     "p_value": stats.kruskal(*groups).pvalue})
    return pd.DataFrame(rows)


def main() -> None:
    ensure_dirs()
    LOGDIR.mkdir(parents=True, exist_ok=True)
    fpb = load_fpb_339()
    assert not fpb.isna().any().any() and (fpb >= 0).all().all() and np.isfinite(fpb.values).all()
    assert not fpb.index.duplicated().any() and not fpb.columns.duplicated().any()
    counts, unit, max_dev = recover_counts(fpb)
    assert max_dev < 1e-6

    approved = pd.read_csv(APPROVED_FEATURE_EXCLUSIONS_339).set_index("circRNA_id")
    assert approved.index.isin(fpb.index).all()
    base_keep = ~fpb.index.isin(approved.index)

    metas = {v: pd.read_csv(OUT_339 / fname, index_col=0, dtype={"Sample_ID": str}, keep_default_na=False)
             for v, (_, fname) in VERSIONS.items()}
    for m in metas.values():
        m.index = m.index.astype(str)
        m["Included_in_AD_vs_Control"] = m["Included_in_AD_vs_Control"].astype(str) == "True"
        for c in ("Age_numeric_capped", "RQN"):
            m[c] = pd.to_numeric(m[c], errors="coerce")
    cohorts = {v: [s for s in fpb.columns if m.at[s, "Included_in_AD_vs_Control"]] for v, m in metas.items()}

    q = sample_qc(fpb.loc[base_keep], counts.loc[base_keep], unit)
    for v, m in metas.items():
        q[f"Diagnosis_group_version_{v}"] = m["Diagnosis_group"]
        q[f"In_cohort_version_{v}"] = m["Included_in_AD_vs_Control"]
    q.to_csv(OUT_339 / "GSE339279_sample_QC.csv")

    fq = feature_qc(fpb, counts, cohorts, approved)
    log = [log_rows(approved.index, DS, "remove circRNA (both versions)", approved["reason"], "present", "removed")]
    summary = {"raw_shape": list(fpb.shape), "missing_values": int(fpb.isna().sum().sum()),
               "zero_fraction_all": round(float((fpb == 0).mean().mean()), 4), "max_count_reconstruction_error": max_dev,
               "approved_exclusions": int((~base_keep).sum()), "pca_features": q.attrs["n_pca_features"],
               "pca_explained_variance_PC1_5": q.attrs["pca_var"],
               "flagged_samples": q.loc[q["QC_flag"] != "", "QC_flag"].to_dict(), "versions": {}}
    conf = []
    for v, (tag, _) in VERSIONS.items():
        cols = cohorts[v]
        c = counts.loc[base_keep, cols]
        zero = c.sum(axis=1) == 0
        keep_ids = c.index[~zero]
        fq[f"Retained_version_{v}"] = fq.index.isin(keep_ids)
        fq[f"Removal_reason_version_{v}"] = np.where(fq.index.isin(approved.index), approved["reason"].reindex(fq.index).fillna(""),
                                                     np.where(fq.index.isin(c.index[zero]), f"zero reads in all {len(cols)} version {v} cohort samples", ""))
        fpb.loc[keep_ids, cols].to_csv(OUT_339 / f"GSE339279_expression_{tag}.csv")
        counts.loc[keep_ids, cols].to_csv(OUT_339 / "additional" / f"GSE339279_backsplice_counts_{tag}.csv")
        log2_expr(counts.loc[keep_ids, cols], unit[cols]).to_csv(OUT_339 / "additional" / f"GSE339279_expression_log2_FPB_{tag}.csv")
        log.append(log_rows(c.index[zero], DS, f"remove circRNA (version {v})", f"zero reads in all {len(cols)} cohort samples",
                            "present", "removed"))
        log.append(log_rows([f"matrix_version_{v}"], DS, "sample restriction",
                            f"version {v} AD-vs-Control cohort; excluded libraries in GSE339279_excluded_samples.csv",
                            f"{fpb.shape[1]} samples", f"{len(cols)} samples"))
        log.append(log_rows([f"matrix_version_{v}"], DS, "feature filter summary",
                            "approved Stage 4 exclusions + zero in cohort", f"{fpb.shape[0]} circRNAs", f"{len(keep_ids)} circRNAs"))
        log.append(log_rows([f"log2_matrix_version_{v}"], DS, "transformation (additional file)",
                            "variance-stabilising log scale with a half-read pseudocount at each sample's depth",
                            "FPB", "log2((count + 0.5) / mapped_bases_billions)"))
        conf.append(confounding(metas[v], q, v))
        summary["versions"][v] = {"samples": len(cols), "AD": int((metas[v].loc[cols, "Diagnosis_group"] == "AD").sum()),
                                  "Control": int((metas[v].loc[cols, "Diagnosis_group"] == "Control").sum()),
                                  "features_after": int(len(keep_ids)), "zero_in_cohort_removed": int(zero.sum())}
    fq.to_csv(OUT_339 / "GSE339279_feature_QC.csv")
    pd.concat(conf).to_csv(QCDIR / "confounding_and_batch_tests.csv", index=False)
    sample_flags = q[q["QC_flag"] != ""]
    log.append(log_rows(sample_flags.index, DS, "flag sample (retained)", sample_flags["QC_flag"], "retained", "retained"))
    log.append(log_rows(["all values"], DS, "count recovery (additional file)",
                        "FPB is an exact multiple of 1 read per sample; counts = FPB / FPB_per_read", "FPB", "integer counts"))
    pd.concat(log, ignore_index=True).to_csv(LOGDIR / "log_03.csv", index=False)
    (QCDIR / "cleaning_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))
    print(pd.concat(conf).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
