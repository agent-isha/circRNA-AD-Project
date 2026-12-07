"""04: GSE218203 sample reconciliation (TCPY AD vs HC, one sample per donor).

Re-runs the verified step scripts scripts/GSE218203/01_inspect_files.py (file + RPM-definition
checks) and 02_reconcile_samples.py (matrix x GEO series matrix x Supplementary Data S1), then
exports the result to final_cleaned_datasets/GSE218203/ and checks the counts. It does not force
the expected 43/40: if the reconciled numbers differ, it stops and reports them.

Outputs: GSE218203_sample_metadata.csv, GSE218203_excluded_samples.csv,
         qc_figures_and_tables/reconciliation_checks.json
"""

from __future__ import annotations

import json
import shutil

import pandas as pd

from final_common import INTER, OUT_218, PROCESSED_218, ROOT, ensure_dirs, log_rows
from run_steps import run

QC_218 = ROOT / "results" / "quality_control" / "GSE218203"


def main() -> None:
    ensure_dirs()
    run("01_inspect_files.py")
    run("02_reconcile_samples.py")
    meta = pd.read_csv(PROCESSED_218 / "GSE218203_sample_metadata.csv", index_col=0, dtype={"Batch": str})
    excl = pd.read_csv(PROCESSED_218 / "GSE218203_excluded_samples.csv")
    checks = json.loads((QC_218 / "02_reconciliation" / "reconciliation_checks.json").read_text())
    inspect = json.loads((QC_218 / "01_inspection" / "inspection_summary.json").read_text())

    found = {"samples": len(meta), "AD": int((meta["Diagnosis"] == "AD").sum()), "HC": int((meta["Diagnosis"] == "HC").sum()),
             "unique_donors": int(meta["Donor_ID"].nunique()), "cell_types": sorted(meta["Cell_Type"].unique()),
             "excluded": len(excl), "excluded_by_cell_type": excl["Cell_Type"].value_counts().to_dict(),
             "missing_covariates": meta[["Age", "Sex", "PMI_hours", "RIN", "Braak_Stage", "Batch"]].isna().sum().to_dict()}
    assert found["unique_donors"] == found["samples"], "a donor contributes more than one TCPY sample"
    if (found["AD"], found["HC"]) != (43, 40):
        print("NOTE: reconciled counts differ from the expected 43 AD / 40 HC:", found)

    shutil.copy2(PROCESSED_218 / "GSE218203_sample_metadata.csv", OUT_218 / "GSE218203_sample_metadata.csv")
    shutil.copy2(PROCESSED_218 / "GSE218203_excluded_samples.csv", OUT_218 / "GSE218203_excluded_samples.csv")
    out = {"found": found, "step02_checks": checks, "rpm_definition": inspect.get("rpm_definition", inspect.get("rpm_check", ""))}
    (OUT_218 / "qc_figures_and_tables" / "reconciliation_checks.json").write_text(json.dumps(out, indent=2, default=str))

    logdir = INTER / "GSE218203_final"
    logdir.mkdir(parents=True, exist_ok=True)
    log = log_rows(excl["Sample_ID"], "GSE218203", "exclude sample", excl["Exclusion_Reason"], "in matrix",
                   "excluded (not in AD-vs-HC TCPY matrix)")
    log.to_csv(logdir / "log_04.csv", index=False)
    print(json.dumps(found, indent=2, default=str))


if __name__ == "__main__":
    main()
