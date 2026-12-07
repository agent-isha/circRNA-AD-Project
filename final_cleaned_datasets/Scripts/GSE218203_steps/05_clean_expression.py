"""Step 5: write original, cleaned and log-transformed expression matrices + the merged cleaning log.

Cleaning applied (and only this):
  1. Samples: keep the 83 TCPY AD/HC samples (step 2).
  2. Features: drop circRNAs with zero back-splice reads in all 83 TCPY samples. They carry no
     information about this cohort (they were detected only in other cell types).
No other filtering is applied here. Detection-based analysis filters are a decision for the
analysis stage (candidate rule counts are reported, not applied).

Transformation (separate file; the RPM matrices are kept unchanged):
  voom-style log-CPM using exactly recovered back-splice counts and the study's own library size
      log2((count + 0.5) / (total_mapped_reads + 1) * 1e6)
  ~ log2(RPM + 0.5 * 1e6 / total_mapped_reads): a half-read pseudocount at each sample's depth.

Outputs (data/processed/GSE218203/):
  GSE218203_expression_original_RPM.csv   all 197 samples x 13,401 circRNAs, values as published
  GSE218203_expression_cleaned_RPM.csv    83 TCPY samples x retained circRNAs, RPM unchanged
  GSE218203_expression_log2_RPM.csv       same shape, voom-style log-CPM (definition above)
  GSE218203_cleaning_log.csv              merged log of every step
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import INTER, PROCESSED, QC, ensure_dirs, load_matrix, write_log

PSEUDOCOUNT = 0.5


def candidate_filter_counts(counts: pd.DataFrame, meta: pd.DataFrame) -> dict:
    """How many circRNAs each possible analysis-time filter would keep (reported, NOT applied)."""
    n_small_group = int(meta["Diagnosis"].value_counts().min())
    # edgeR filterByExpr defaults: min.count=10 at median library size, min.prop=0.7, large.n=10.
    min_samples = 10 + (n_small_group - 10) * 0.7
    lib = meta["Total_mapped_reads"]
    cpm_cut = 10 / lib.median() * 1e6
    cpm = counts / lib * 1e6
    return {
        ">=1 read in >=10% of samples": int(((counts > 0).mean(axis=1) >= 0.10).sum()),
        ">=1 read in >=25% of samples": int(((counts > 0).mean(axis=1) >= 0.25).sum()),
        ">=1 read in >=50% of samples": int(((counts > 0).mean(axis=1) >= 0.50).sum()),
        ">=2 reads in >=10% of samples": int(((counts >= 2).mean(axis=1) >= 0.10).sum()),
        f"filterByExpr-like (CPM>={cpm_cut:.3f} in >={min_samples:.0f} samples; lib=total mapped)":
            int(((cpm >= cpm_cut).sum(axis=1) >= min_samples - 1e-9).sum()),
        f">=1 read in >= {n_small_group // 4} samples of EACH group (25% of smaller group)":
            int(((counts[meta.index[meta.Diagnosis == 'AD']] > 0).sum(axis=1) >= n_small_group // 4).mul(
                (counts[meta.index[meta.Diagnosis == 'HC']] > 0).sum(axis=1) >= n_small_group // 4).sum()),
    }


def main() -> None:
    ensure_dirs()
    original = load_matrix()
    original.to_csv(PROCESSED / "GSE218203_expression_original_RPM.csv")

    meta = pd.read_csv(PROCESSED / "GSE218203_sample_metadata.csv", index_col=0, dtype={"Batch": str})
    counts = pd.read_csv(INTER / "TCPY_backsplice_counts_recovered.csv", index_col=0)
    rpm = original[meta.index]
    assert list(counts.columns) == list(rpm.columns) and counts.index.equals(rpm.index)

    keep = counts.sum(axis=1) > 0
    removed = rpm.index[~keep]
    cleaned = rpm.loc[keep]
    cleaned.to_csv(PROCESSED / "GSE218203_expression_cleaned_RPM.csv")

    lib = meta["Total_mapped_reads"]
    log2 = np.log2((counts.loc[keep] + PSEUDOCOUNT) / (lib + 1) * 1e6)
    log2.to_csv(PROCESSED / "GSE218203_expression_log2_RPM.csv")
    floor = np.log2(PSEUDOCOUNT / (lib + 1) * 1e6)

    # record retention in the annotation and feature QC tables
    for name in ("GSE218203_circRNA_annotations.csv", "GSE218203_feature_QC.csv"):
        path = PROCESSED / name
        t = pd.read_csv(path, keep_default_na=False)
        t["Retained_in_cleaned_matrix"] = t["Original_ID"].isin(cleaned.index)
        t["Removal_reason"] = np.where(t["Retained_in_cleaned_matrix"], "", "zero reads in all 83 TCPY samples")
        t.to_csv(path, index=False)

    filters = candidate_filter_counts(counts.loc[keep], meta)
    summary = {
        "original_shape": list(original.shape), "cleaned_shape": list(cleaned.shape),
        "features_removed_all_zero_in_TCPY": int(len(removed)),
        "log2_definition": "log2((count + 0.5) / (total_mapped_reads + 1) * 1e6); counts recovered exactly from RPM",
        "log2_floor_for_zero_range": [round(float(floor.min()), 3), round(float(floor.max()), 3)],
        "log2_value_range": [round(float(log2.min().min()), 3), round(float(log2.max().max()), 3)],
        "max_abs_diff_log2_vs_log2(RPM+0.5e6/mapped)": float((log2 - np.log2(cleaned + PSEUDOCOUNT * 1e6 / lib)).abs().max().max()),
        "candidate_analysis_filters_NOT_applied": filters,
        "missing_values": {"original": int(original.isna().sum().sum()), "cleaned": int(cleaned.isna().sum().sum()),
                           "log2": int(log2.isna().sum().sum())},
    }
    (QC / "05_cleaning_summary.json").write_text(json.dumps(summary, indent=2))

    write_log("05_clean_expression", [
        {"step": "export", "operation": "write published matrix unchanged as CSV", "input": "raw .tab.gz",
         "output": "GSE218203_expression_original_RPM.csv", "samples_before": original.shape[1], "samples_after": original.shape[1],
         "features_before": original.shape[0], "features_after": original.shape[0], "details": "no value changes"},
        {"step": "sample restriction", "operation": "keep 83 TCPY AD/HC samples (from step 2)", "input": "original RPM",
         "output": "GSE218203_expression_cleaned_RPM.csv", "samples_before": original.shape[1], "samples_after": rpm.shape[1],
         "features_before": rpm.shape[0], "features_after": rpm.shape[0], "details": "114 non-TCPY samples excluded"},
        {"step": "feature filter", "operation": "drop circRNAs with zero reads in all 83 TCPY samples", "input": "TCPY RPM",
         "output": "GSE218203_expression_cleaned_RPM.csv", "samples_before": rpm.shape[1], "samples_after": cleaned.shape[1],
         "features_before": rpm.shape[0], "features_after": cleaned.shape[0],
         "details": f"{len(removed)} removed; no other feature filter applied"},
        {"step": "transformation", "operation": "voom-style log-CPM with 0.5-read pseudocount", "input": "recovered counts + total mapped reads",
         "output": "GSE218203_expression_log2_RPM.csv", "samples_before": cleaned.shape[1], "samples_after": log2.shape[1],
         "features_before": cleaned.shape[0], "features_after": log2.shape[0], "details": summary["log2_definition"]},
    ])
    parts = [pd.read_csv(INTER / f"log_{s}.csv") for s in
             ("01_inspect_files", "02_reconcile_samples", "03_annotate_circrnas", "04_quality_control", "05_clean_expression")]
    log = pd.concat(parts, ignore_index=True)
    log.insert(0, "order", range(1, len(log) + 1))
    log.to_csv(PROCESSED / "GSE218203_cleaning_log.csv", index=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
