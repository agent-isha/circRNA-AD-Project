"""Step 2: reconcile sample identity and diagnosis across the matrix, GEO and Sheet S1.

Selects the AD-vs-HC cohort = TCPY samples only. Labels come from the source records;
nothing is inferred from expression.

Outputs:
  data/intermediate/GSE218203/sample_reconciliation_all_197.csv
  data/processed/GSE218203/GSE218203_sample_metadata.csv      (included TCPY samples)
  data/processed/GSE218203/GSE218203_excluded_samples.csv
  results/quality_control/GSE218203/02_reconciliation/reconciliation_checks.json
"""

from __future__ import annotations

import json

import pandas as pd

from common import (CELL_TYPE_FOR_AD_COMPARISON, INTER, MAPPED_READS_COL, PROCESSED, QC, ensure_dirs,
                    load_matrix, load_s1, load_series_samples, write_log)

OUT = QC / "02_reconciliation"


def to_number(series: pd.Series) -> pd.Series:
    """Numeric conversion; text 'NA' or blanks become missing (recorded, never filled)."""
    return pd.to_numeric(series.astype(str).str.strip().replace({"NA": None, "": None, "nan": None}), errors="coerce")


def build_table(m: pd.DataFrame, s1: pd.DataFrame, geo: pd.DataFrame) -> pd.DataFrame:
    s1 = s1.set_index("SOURCE_SAMPLE_ID")
    geo = geo.set_index("geo_source_sampleid")
    t = pd.DataFrame(index=pd.Index(m.columns, name="Sample_ID"))
    t["GSM"] = geo["geo_accession"].reindex(t.index)
    t["GEO_title"] = geo["title"].reindex(t.index)
    t["Donor_ID"] = s1["SOURCE_SUBJECT_ID"].reindex(t.index)
    t["Donor_ID_GEO"] = geo["geo_source_subjectid"].reindex(t.index)
    t["BRAINcode_subject_ID"] = s1["SUBJECT_ID"].reindex(t.index)
    t["Cell_Type"] = s1["CELL"].reindex(t.index)
    t["Cell_Type_GEO"] = geo["geo_cell_type"].reindex(t.index)
    t["Diagnosis"] = s1["DX"].reindex(t.index)
    t["Diagnosis_GEO"] = geo["geo_disease_state"].reindex(t.index)
    t["Diagnosis_in_column_name"] = t.index.str.split("_").str[0]
    t["Age"] = to_number(s1["AGE"].reindex(t.index))
    t["Sex"] = s1["SEX"].reindex(t.index)
    t["PMI_hours"] = to_number(s1["PMI"].reindex(t.index))
    t["RIN"] = to_number(s1["RIN"].reindex(t.index))
    t["Braak_Stage"] = to_number(s1["AD Braak stage"].reindex(t.index))
    t["Lewy_Body_Stage_ULBSS"] = s1["Unified Lewy Body Staging System"].reindex(t.index).replace("", pd.NA)
    t["Batch"] = s1["BATCH"].reindex(t.index).astype(str)
    t["Batch_GEO"] = geo["geo_batch"].reindex(t.index)
    t["Replicate"] = s1["REPLICATE"].reindex(t.index)
    t["BRAINcode_version"] = s1["BRAINcode version"].reindex(t.index)
    t["Total_sequenced_reads"] = to_number(s1["total_sequenced_reads (R1+R2 from raw fastq)"].reindex(t.index))
    t["Total_mapped_reads"] = to_number(s1[MAPPED_READS_COL].reindex(t.index))
    t["Unique_mappers"] = to_number(s1["total_unique_mappers (samflag: NH:i:1)"].reindex(t.index))
    t["Mappability"] = to_number(s1["Mappability (flag when <60%)"].reindex(t.index))
    t["Pct_uniquely_mapped"] = to_number(s1["% of uniquely mapped reads"].reindex(t.index))
    t["Pct_back_spliced_reads"] = to_number(s1["% of back-spliced reads"].reindex(t.index))
    return t


def consistency_checks(t: pd.DataFrame) -> dict:
    return {
        "matrix_columns": int(len(t)),
        "in_S1": int(t["Donor_ID"].notna().sum()),
        "in_GEO": int(t["GSM"].notna().sum()),
        "donor_id_S1_vs_GEO_mismatch": int((t["Donor_ID"] != t["Donor_ID_GEO"]).sum()),
        "cell_type_S1_vs_GEO_mismatch": int((t["Cell_Type"] != t["Cell_Type_GEO"]).sum()),
        "diagnosis_S1_vs_GEO_mismatch": int((t["Diagnosis"] != t["Diagnosis_GEO"]).sum()),
        "diagnosis_S1_vs_column_name_mismatch": int((t["Diagnosis"] != t["Diagnosis_in_column_name"]).sum()),
        "batch_S1_vs_GEO_mismatch": int((t["Batch"] != t["Batch_GEO"]).sum()),
        "donors_with_conflicting_diagnosis": int((t.groupby("Donor_ID")["Diagnosis"].nunique() > 1).sum()),
    }


def select_cohort(t: pd.DataFrame) -> pd.DataFrame:
    t = t.copy()
    t["Included"] = False
    t["Exclusion_Reason"] = ""
    is_tcpy = t["Cell_Type"] == CELL_TYPE_FOR_AD_COMPARISON
    t.loc[~is_tcpy, "Exclusion_Reason"] = "not TCPY: cell type " + t.loc[~is_tcpy, "Cell_Type"] + \
        " is not part of the AD-vs-HC comparison"
    tcpy = t[is_tcpy]
    # Within TCPY: one sample per donor, diagnosis AD or HC only.
    dup_donor = tcpy["Donor_ID"].duplicated(keep=False)
    bad_dx = ~tcpy["Diagnosis"].isin(["AD", "HC"])
    t.loc[tcpy.index[dup_donor], "Exclusion_Reason"] = "duplicate donor within TCPY (needs review)"
    t.loc[tcpy.index[bad_dx], "Exclusion_Reason"] = "TCPY diagnosis not AD/HC"
    t.loc[tcpy.index[~dup_donor & ~bad_dx], "Included"] = True
    other_cells = t[~is_tcpy].groupby("Donor_ID")["Cell_Type"].apply(lambda s: ";".join(sorted(set(s))))
    t["Donor_also_has_other_cell_types"] = t["Donor_ID"].map(other_cells).fillna("")
    return t


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    m = load_matrix()
    t = select_cohort(build_table(m, load_s1(), load_series_samples()))
    t.to_csv(INTER / "sample_reconciliation_all_197.csv")

    inc = t[t["Included"]]
    required = ["Donor_ID", "Cell_Type", "Diagnosis", "Age", "Sex", "PMI_hours", "RIN", "Braak_Stage", "Batch"]
    checks = consistency_checks(t)
    checks.update({
        "TCPY_samples": int((t["Cell_Type"] == "TCPY").sum()),
        "included": int(len(inc)),
        "included_by_diagnosis": inc["Diagnosis"].value_counts().to_dict(),
        "included_unique_donors": int(inc["Donor_ID"].nunique()),
        "included_replicate_values": inc["Replicate"].value_counts().to_dict(),
        "included_donors_with_other_cell_types": int((inc["Donor_also_has_other_cell_types"] != "").sum()),
        "included_donors_with_other_cell_types_by_dx": inc.loc[inc["Donor_also_has_other_cell_types"] != "", "Diagnosis"].value_counts().to_dict(),
        "missing_covariates_in_included": {c: int(inc[c].isna().sum()) for c in required},
        "excluded_by_reason": t.loc[~t["Included"], "Exclusion_Reason"].value_counts().to_dict(),
        "all_197_unique_donors": int(t["Donor_ID"].nunique()),
        "all_197_missing": {"PMI_hours": int(t["PMI_hours"].isna().sum()), "Braak_Stage": int(t["Braak_Stage"].isna().sum()),
                            "Lewy_Body_Stage_ULBSS": int(t["Lewy_Body_Stage_ULBSS"].isna().sum())},
    })
    (OUT / "reconciliation_checks.json").write_text(json.dumps(checks, indent=2, default=str))

    cols = ["GSM", "Donor_ID", "BRAINcode_subject_ID", "Cell_Type", "Diagnosis", "Age", "Sex", "PMI_hours", "RIN",
            "Braak_Stage", "Lewy_Body_Stage_ULBSS", "Batch", "Replicate", "BRAINcode_version", "Total_sequenced_reads",
            "Total_mapped_reads", "Unique_mappers", "Mappability", "Pct_uniquely_mapped", "Pct_back_spliced_reads",
            "Donor_also_has_other_cell_types", "Included", "Exclusion_Reason"]
    inc[cols].to_csv(PROCESSED / "GSE218203_sample_metadata.csv")
    t.loc[~t["Included"], ["GSM", "Donor_ID", "Cell_Type", "Diagnosis", "Exclusion_Reason"]].to_csv(
        PROCESSED / "GSE218203_excluded_samples.csv")

    write_log("02_reconcile_samples", [{
        "step": "sample selection", "operation": "keep TCPY samples with AD/HC diagnosis, one per donor",
        "input": "matrix columns + GEO series matrix + Sheet S1", "output": "GSE218203_sample_metadata.csv",
        "samples_before": len(t), "samples_after": len(inc), "features_before": m.shape[0], "features_after": m.shape[0],
        "details": json.dumps(checks["excluded_by_reason"])}])
    print(json.dumps(checks, indent=2, default=str))


if __name__ == "__main__":
    main()
