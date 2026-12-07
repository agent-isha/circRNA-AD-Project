"""02: GSE339279 sample reconciliation and the two label versions.

Version A ("original"): GEO characteristics exactly as published.
Version B ("proposed corrected"): characteristics re-attached by the two-break shift inferred in
  Stage 4 (scripts/02c, 02g). Sex and RQN support the shift; raw reads confirm sex. Diagnosis,
  age and batch are ASSUMED to have moved with them; that is not independently confirmed.

Both versions list all 128 libraries of the circRNA matrix. Libraries outside each version's
AD-vs-Control cohort stay in the table with their reason (Other, missing diagnosis, or
unassigned near a break point); they are never relabelled as AD or Control.

Also re-derives, from the files themselves, every number reported for the label investigation.

Outputs (final_cleaned_datasets/GSE339279/):
  GSE339279_metadata_original_labels.csv
  GSE339279_metadata_proposed_corrected_labels.csv
  GSE339279_excluded_samples.csv
  qc_figures_and_tables/reconciliation_checks.json
Log part: data/intermediate/GSE339279_final/log_02.csv
"""

from __future__ import annotations

import json

import pandas as pd

from final_common import (INTER, LABELS_339, META, OUT_339, QC_STAGE4, diagnosis_group, ensure_dirs, load_fpb_339,
                          log_rows, recover_counts)

DS = "GSE339279"
LOGDIR = INTER / "GSE339279_final"


def depth_table(fpb: pd.DataFrame) -> pd.DataFrame:
    counts, unit, max_dev = recover_counts(fpb)
    assert max_dev < 1e-6, f"FPB values are not whole multiples of the per-sample unit (max dev {max_dev})"
    return pd.DataFrame({"FPB_per_read": unit, "Mapped_bases_billions_implied": 1 / unit,
                         "Total_BSJ_reads": counts.sum(), "Detected_circRNAs_all_5296": (counts > 0).sum()})


def build_version(labels: pd.DataFrame, depth: pd.DataFrame, version: str) -> pd.DataFrame:
    """One metadata table for one label version; all 128 matrix libraries."""
    pre = "geo_" if version == "A" else "corrected_"
    t = pd.DataFrame(index=labels.index)
    t["Donor_ID"] = labels.index  # library number = donor number in GSE339279 (one donor, three library types)
    t["GSM_of_data"] = labels["geo_accession_of_data"]
    t["SRA_run"] = labels["run_accession"]
    t["Label_version"] = "A: original GEO" if version == "A" else "B: proposed corrected (inferred, not confirmed)"
    t["Metadata_source_GSM"] = labels["geo_accession_of_data"] if version == "A" else labels["metadata_taken_from_gsm"]
    t["Label_status"] = "as published on GEO" if version == "A" else labels["label_status"]
    unassigned = (version == "B") & labels["label_status"].str.startswith("unassigned")
    t["Diagnosis_detailed"] = labels[f"{pre}ad_status"].where(~unassigned, "")
    t["Diagnosis_group"] = [("Unassigned" if u else "Missing" if s in ("", "NA") else diagnosis_group(s))
                            for s, u in zip(t["Diagnosis_detailed"], unassigned)]
    t["Included_in_AD_vs_Control"] = t["Diagnosis_group"].isin(["AD", "Control"])
    t["Exclusion_reason"] = t["Diagnosis_group"].map({
        "Other": "diagnosis 'Other' (neither AD nor control)", "Missing": "diagnosis missing ('NA') on GEO",
        "Unassigned": "within break-point uncertainty of the label shift; no reliable label"}).fillna("")
    t["Age"] = labels[f"{pre}age"]
    t["Age_90plus"] = t["Age"].eq("90+")
    t["Age_numeric_capped"] = pd.to_numeric(t["Age"].str.replace("+", "", regex=False), errors="coerce")
    t["Sex"] = labels[f"{pre}sex"]
    t["RQN"] = pd.to_numeric(labels[f"{pre}rqn"], errors="coerce")
    t["Batch"] = labels[f"{pre}batch"]
    t["Sex_from_raw_reads"] = labels["sex_from_raw_reads"]
    t["Sex_matches_raw_reads"] = [("" if s == "" else s == r) for s, r in zip(t["Sex"], t["Sex_from_raw_reads"])]
    t = t.join(depth)
    t.index.name = "Sample_ID"
    return t


def checks(labels_all: pd.DataFrame, matrix_ids: list[str], a: pd.DataFrame, b: pd.DataFrame) -> dict:
    reads = pd.read_csv(QC_STAGE4 / "raw_read_sex_comparison.csv", dtype=str, keep_default_na=False)
    parsed = pd.read_csv(META / "GSE339279_metadata_parsed_all_426_libraries.csv", dtype=str, keep_default_na=False)
    parsed = parsed[parsed["library_type"] == "total RNA-Seq"].set_index("library_name")
    lab = labels_all.set_index("library_name")
    geo_fields_match = all((lab[f"geo_{f}"] == parsed.loc[lab.index, f]).all() for f in ("ad_status", "sex", "age", "rqn", "batch"))
    return {
        "libraries_with_labels": len(labels_all), "matrix_libraries": len(matrix_ids),
        "matrix_libraries_all_in_label_table": set(matrix_ids) <= set(lab.index),
        "duplicate_sample_ids": int(pd.Index(matrix_ids).duplicated().sum()),
        "duplicate_gsm": int(lab["geo_accession_of_data"].duplicated().sum()),
        "geo_fields_in_label_table_equal_parsed_series_matrix": bool(geo_fields_match),
        "raw_read_runs_checked": len(reads),
        "raw_reads_vs_processed_total_linear_agree": int((reads["reads_sex"] == reads["total_linear_sex"]).sum()),
        "raw_reads_vs_GEO_sex_disagree": int((reads["reads_sex"] != reads["geo_sex"]).sum()),
        "raw_reads_vs_proposed_mapping_agree": int((reads["reads_sex"] == reads["proposed_sex"]).sum()),
        "version_A_groups_128": a["Diagnosis_group"].value_counts().to_dict(),
        "version_B_groups_128": b["Diagnosis_group"].value_counts().to_dict(),
        "version_A_detailed_in_cohort": a.loc[a["Included_in_AD_vs_Control"], "Diagnosis_detailed"].value_counts().to_dict(),
        "version_B_detailed_in_cohort": b.loc[b["Included_in_AD_vs_Control"], "Diagnosis_detailed"].value_counts().to_dict(),
        "version_A_sex_mismatch_with_raw_reads": int((a["Sex_matches_raw_reads"] == False).sum()),  # noqa: E712
        "version_B_sex_mismatch_with_raw_reads": int((b["Sex_matches_raw_reads"] == False).sum()),  # noqa: E712
        "diagnosis_group_changes_A_to_B_among_both_in_cohort": int(
            ((a["Diagnosis_group"] != b["Diagnosis_group"]) & a["Included_in_AD_vs_Control"] & b["Included_in_AD_vs_Control"]).sum()),
        "detailed_diagnosis_changes_A_to_B_among_assigned": int(
            ((a["Diagnosis_detailed"] != b["Diagnosis_detailed"]) & (b["Diagnosis_group"] != "Unassigned")).sum()),
    }


def main() -> None:
    ensure_dirs()
    LOGDIR.mkdir(parents=True, exist_ok=True)
    fpb = load_fpb_339()
    matrix_ids = list(fpb.columns)
    labels_all = pd.read_csv(LABELS_339, dtype=str, keep_default_na=False)
    labels = labels_all.set_index("library_name").loc[matrix_ids]
    depth = depth_table(fpb)

    a, b = build_version(labels, depth, "A"), build_version(labels, depth, "B")
    a.to_csv(OUT_339 / "GSE339279_metadata_original_labels.csv")
    b.to_csv(OUT_339 / "GSE339279_metadata_proposed_corrected_labels.csv")

    excl = pd.concat([t.loc[~t["Included_in_AD_vs_Control"], ["GSM_of_data", "Diagnosis_detailed", "Diagnosis_group",
                                                              "Exclusion_reason"]].assign(Label_version=v)
                      for v, t in (("A", a), ("B", b))]).reset_index()
    excl.to_csv(OUT_339 / "GSE339279_excluded_samples.csv", index=False)

    res = checks(labels_all, matrix_ids, a, b)
    (OUT_339 / "qc_figures_and_tables" / "reconciliation_checks.json").write_text(json.dumps(res, indent=2))

    log = []
    for v, t in (("A", a), ("B", b)):
        x = t[~t["Included_in_AD_vs_Control"]]
        log.append(log_rows(x.index, DS, f"exclude sample from version {v} AD-vs-Control matrix", x["Exclusion_reason"],
                            "in matrix", f"excluded from version {v} (kept in metadata)"))
    changed = (a["Diagnosis_detailed"] != b["Diagnosis_detailed"])
    for field in ("Diagnosis_detailed", "Sex", "Age", "RQN", "Batch"):
        diff = (a[field].astype(str) != b[field].astype(str)) & (b["Diagnosis_group"] != "Unassigned")
        log.append(log_rows(a.index[diff], DS, f"version B label: {field}",
                            "two-break shift of GEO characteristics (Stage 4); inferred, not confirmed by submitters",
                            a.loc[diff, field].astype(str), b.loc[diff, field].astype(str)))
    un = b["Diagnosis_group"] == "Unassigned"
    log.append(log_rows(b.index[un], DS, "version B label: set unassigned", "break-point uncertainty",
                        a.loc[un, "Diagnosis_detailed"], "Unassigned"))
    pd.concat(log, ignore_index=True).to_csv(LOGDIR / "log_02.csv", index=False)
    print(json.dumps(res, indent=2))
    print("labels changed between versions (detailed diagnosis, incl. unassigned):", int(changed.sum()))


if __name__ == "__main__":
    main()
