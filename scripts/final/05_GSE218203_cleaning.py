"""05: GSE218203 expression cleaning and QC.

Re-runs the verified step scripts (scripts/GSE218203/): 03_annotate_circrnas.py (needed first:
the cleaning step records retention in the annotation table), 04_quality_control.py and
05_clean_expression.py, then exports to final_cleaned_datasets/GSE218203/.

What those steps do (details in Reports/GSE218203_preprocessing_report.md):
  * RPM verified as back-splice reads x 1e6 / total mapped reads (exact for all 197 samples), so
    integer counts are recovered exactly; RPM is never treated as counts.
  * Keep the 83 TCPY AD/HC samples; drop circRNAs with zero reads in all 83. Nothing else removed.
  * log2 file: log2((count + 0.5) / (total_mapped_reads + 1) * 1e6) (approved 0.5-read offset).
  * QC: detection, depth, Spearman correlation, PCA, robust-z flags, sex check, confounding and
    batch tests. Flagged samples and the 4 Braak-4 controls are retained and logged.

Outputs: GSE218203_expression_cleaned_RPM.csv, GSE218203_expression_log2_RPM.csv,
         GSE218203_sample_QC.csv, GSE218203_feature_QC.csv, additional/ (original RPM, counts),
         qc_figures_and_tables/ (QC tables and figures)
"""

from __future__ import annotations

import json
import shutil

import pandas as pd

from final_common import INTER, OUT_218, PROCESSED_218, ROOT, ensure_dirs, log_rows
from run_steps import run

QC_218 = ROOT / "results" / "quality_control" / "GSE218203"
DS = "GSE218203"


def main() -> None:
    ensure_dirs()
    for step in ("03_annotate_circrnas.py", "04_quality_control.py", "05_clean_expression.py"):
        run(step)
    for name in ("GSE218203_expression_cleaned_RPM.csv", "GSE218203_expression_log2_RPM.csv",
                 "GSE218203_sample_QC.csv", "GSE218203_feature_QC.csv"):
        shutil.copy2(PROCESSED_218 / name, OUT_218 / name)
    shutil.copy2(PROCESSED_218 / "GSE218203_expression_original_RPM.csv", OUT_218 / "additional" / "GSE218203_expression_original_RPM_all197.csv")
    meta = pd.read_csv(PROCESSED_218 / "GSE218203_sample_metadata.csv", index_col=0)
    counts = pd.read_csv(INTER / "GSE218203" / "TCPY_backsplice_counts_recovered.csv", index_col=0)
    cleaned = pd.read_csv(PROCESSED_218 / "GSE218203_expression_cleaned_RPM.csv", index_col=0)
    counts.loc[cleaned.index, meta.index].to_csv(OUT_218 / "additional" / "GSE218203_backsplice_counts_cleaned.csv")
    qcdir = OUT_218 / "qc_figures_and_tables"
    for p in list((QC_218 / "04_qc").glob("*")) + [QC_218 / "05_cleaning_summary.json", QC_218 / "01_inspection" / "rpm_definition_check.csv"]:
        shutil.copy2(p, qcdir / p.name)

    fq = pd.read_csv(PROCESSED_218 / "GSE218203_feature_QC.csv", keep_default_na=False)
    removed = fq[fq["Retained_in_cleaned_matrix"].astype(str) == "False"]
    sq = pd.read_csv(PROCESSED_218 / "GSE218203_sample_QC.csv", keep_default_na=False)
    flagged = sq[sq["QC_flag"] != ""]
    braak4 = meta[(meta["Diagnosis"] == "HC") & (meta["Braak_Stage"] >= 4)]
    summary = json.loads((QC_218 / "05_cleaning_summary.json").read_text())
    log = pd.concat([
        log_rows(removed["Original_ID"], DS, "remove circRNA", "zero reads in all 83 TCPY samples", "present", "removed"),
        log_rows(flagged["Sample_ID"], DS, "flag sample (retained)", flagged["QC_flag"], "retained", "retained"),
        log_rows(braak4.index, DS, "flag sample (retained)", "HC with Braak stage 4; for sensitivity analysis",
                 "retained", "retained"),
        log_rows(["matrix"], DS, "sample restriction", "TCPY AD/HC only (one sample per donor)",
                 f"{summary['original_shape'][1]} samples", f"{summary['cleaned_shape'][1]} samples"),
        log_rows(["matrix"], DS, "feature filter summary", "zero reads in all 83 TCPY samples",
                 f"{summary['original_shape'][0]} circRNAs", f"{summary['cleaned_shape'][0]} circRNAs"),
        log_rows(["all values"], DS, "count recovery (additional file)",
                 "RPM = reads x 1e6 / total mapped reads, exact for every sample", "RPM", "integer counts"),
        log_rows(["log2 matrix"], DS, "transformation", "voom-style log-CPM, 0.5-read pseudocount (approved U4)",
                 "RPM", summary["log2_definition"]),
    ], ignore_index=True)
    logdir = INTER / "GSE218203_final"
    logdir.mkdir(parents=True, exist_ok=True)
    log.to_csv(logdir / "log_05.csv", index=False)
    print(json.dumps({"removed_features": len(removed), "flagged_samples": flagged["Sample_ID"].tolist(),
                      "braak4_hc": braak4.index.tolist(), "cleaned_shape": summary["cleaned_shape"]}, indent=2))


if __name__ == "__main__":
    main()
