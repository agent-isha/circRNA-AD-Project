"""08: validate every output, write the manifest, and build final_cleaned_datasets.zip.

Copies the reports (reports/final_package/*.md and the GSE218203 preprocessing report) and the
scripts needed to reproduce the cleaning into final_cleaned_datasets/, then checks:
  * every CSV reopens; expected dimensions
  * expression columns == metadata rows of the cohort; no duplicate sample or feature IDs
  * expression values identical to the published values (no silent changes), no missing values
  * diagnosis labels match their scenario; unassigned / Other / missing never in a cohort
  * annotation and feature QC tables cover every expression feature
  * raw files unchanged since script 01 (SHA-256)
  * the zip contains every file and passes a CRC test
Writes Reports/validation_results.json and MANIFEST.csv. Exits with an error if any check fails.
"""

from __future__ import annotations

import json
import shutil
import zipfile

import numpy as np
import pandas as pd

from final_common import (FINAL, LABELS_339, OUT_218, OUT_339, RAW_218, REPORTS, ROOT, SCRIPTS_OUT, ZIP_PATH,
                          diagnosis_group, load_fpb_339, sha256)

SCRIPT_SOURCES = {
    "final": sorted((ROOT / "scripts" / "final").glob("*.py")),
    "GSE218203_steps": [ROOT / "scripts" / "GSE218203" / f for f in
                        ("common.py", "liftover.py", "01_inspect_files.py", "02_reconcile_samples.py", "03_annotate_circrnas.py",
                         "04_quality_control.py", "05_clean_expression.py", "07_liftover_hg38.py")],
    "GSE339279_label_investigation": [ROOT / "scripts" / f for f in
                                      ("01_inspect_dataset.py", "02_clean_qc.py", "02b_sex_concordance.py",
                                       "02c_label_alignment_check.py", "02d_raw_read_sex_check.py", "02e_compare_read_sex.py",
                                       "02f_batch_age_alignment_check.py", "02g_write_corrected_labels.py")],
    "tests": [ROOT / "scripts" / "GSE218203" / "tests" / "test_liftover.py", ROOT / "scripts" / "tests" / "test_raw_read_sex_check.py",
              ROOT / "scripts" / "final" / "tests" / "test_final_helpers.py"],
}
REPORT_SOURCES = [ROOT / "reports" / "final_package" / f for f in
                  ("GSE339279_preprocessing_report.md", "overall_data_cleaning_report.md", "data_dictionary.md")] + \
                 [ROOT / "reports" / "GSE218203_preprocessing_report.md", ROOT / "reports" / "stage4_cleaning_report_interim.md"]

PURPOSE = {
    "GSE339279_expression_original_labels.csv": "Cleaned FPB matrix (circRNAs x samples), version A cohort (GEO labels)",
    "GSE339279_expression_proposed_corrected_labels.csv": "Cleaned FPB matrix, version B cohort (proposed corrected labels)",
    "GSE339279_metadata_original_labels.csv": "All 128 libraries with GEO labels, covariates, depth, inclusion flag (version A)",
    "GSE339279_metadata_proposed_corrected_labels.csv": "All 128 libraries with proposed corrected labels (version B; inferred)",
    "GSE339279_circRNA_annotations.csv": "circRNA coordinates (GRCh38), strand, host transcript/gene, flags, retention",
    "GSE339279_sample_QC.csv": "Per-library QC metrics, PCA, robust-z flags (labels not used)",
    "GSE339279_feature_QC.csv": "Per-circRNA detection/abundance QC, flags, retention per version",
    "GSE339279_excluded_samples.csv": "Libraries outside each version's AD-vs-Control cohort, with reason",
    "GSE339279_cleaning_log.csv": "Every exclusion, label change and transformation (required log format)",
    "GSE339279_backsplice_counts_original_labels.csv": "Additional: exact integer back-splice counts, version A cohort",
    "GSE339279_backsplice_counts_proposed_corrected_labels.csv": "Additional: exact integer back-splice counts, version B cohort",
    "GSE339279_expression_log2_FPB_original_labels.csv": "Additional: log2((count+0.5)/mapped Gb), version A cohort",
    "GSE339279_expression_log2_FPB_proposed_corrected_labels.csv": "Additional: log2((count+0.5)/mapped Gb), version B cohort",
    "GSE218203_expression_cleaned_RPM.csv": "Cleaned RPM matrix (circRNAs x 83 TCPY samples), values as published",
    "GSE218203_expression_log2_RPM.csv": "log2((count+0.5)/(mapped reads+1)*1e6), same shape",
    "GSE218203_sample_metadata.csv": "83 TCPY donors: diagnosis, age, sex, PMI, RIN, Braak, batch, depth",
    "GSE218203_circRNA_annotations.csv": "hg19 coordinates, strand, host gene, flags, hg38 liftover IDs",
    "GSE218203_sample_QC.csv": "Per-sample QC metrics, PCA, robust-z flags, sex check",
    "GSE218203_feature_QC.csv": "Per-circRNA QC metrics, flags, retention",
    "GSE218203_excluded_samples.csv": "114 non-TCPY samples, with reason",
    "GSE218203_cleaning_log.csv": "Every exclusion, flag and transformation (required log format)",
    "GSE218203_backsplice_counts_cleaned.csv": "Additional: exact integer back-splice counts, cleaned matrix shape",
    "GSE218203_expression_original_RPM_all197.csv": "Additional: published RPM matrix, all 197 samples, unchanged",
    "dataset_inventory.csv": "Every input file: size, opens, SHA-256, checksum vs recorded",
}


def read(path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, keep_default_na=False, **kw)


def copy_inputs() -> None:
    for group, files in SCRIPT_SOURCES.items():
        dest = SCRIPTS_OUT / group
        dest.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(f, dest / f.name)
    for f in REPORT_SOURCES:
        shutil.copy2(f, REPORTS / f.name)


def check_339(fail: list, info: dict) -> None:
    raw = load_fpb_339()
    labels = read(LABELS_339, dtype=str).set_index("library_name")
    for v, tag, src in (("A", "original_labels", "geo_ad_status"), ("B", "proposed_corrected_labels", "corrected_ad_status")):
        e = pd.read_csv(OUT_339 / f"GSE339279_expression_{tag}.csv", index_col=0)
        m = read(OUT_339 / f"GSE339279_metadata_{tag}.csv", dtype={"Sample_ID": str}).set_index("Sample_ID")
        cohort = m.index[m["Included_in_AD_vs_Control"].astype(str) == "True"]
        info[f"GSE339279_{v}"] = {"expression_shape": list(e.shape), "metadata_rows": len(m), "cohort": len(cohort),
                                  "groups_in_cohort": m.loc[cohort, "Diagnosis_group"].value_counts().to_dict()}
        if list(e.columns) != list(cohort):
            fail.append(f"339 {v}: expression columns != cohort rows of metadata")
        if e.columns.duplicated().any() or e.index.duplicated().any() or m.index.duplicated().any():
            fail.append(f"339 {v}: duplicate IDs")
        if e.isna().any().any() or not np.array_equal(e.values, raw.loc[e.index, e.columns].values):
            fail.append(f"339 {v}: values differ from published FPB or contain NaN")
        if set(m.loc[cohort, "Diagnosis_group"]) - {"AD", "Control"}:
            fail.append(f"339 {v}: non AD/Control label inside cohort")
        if not (m.loc[cohort, "Diagnosis_group"] == labels.loc[cohort, src].map(diagnosis_group)).all():
            fail.append(f"339 {v}: diagnosis does not match its label source")
        if v == "B":
            un = m.index[m["Diagnosis_group"] == "Unassigned"]
            if len(un) != 12 or set(un) & set(e.columns) or (m.loc[un, "Diagnosis_detailed"] != "").any():
                fail.append("339 B: unassigned libraries mishandled")
        if set(m.index[m["Diagnosis_group"].isin(["Other", "Missing"])]) & set(e.columns):
            fail.append(f"339 {v}: Other/Missing library inside matrix")
        for extra, kind in ((f"GSE339279_backsplice_counts_{tag}.csv", "counts"), (f"GSE339279_expression_log2_FPB_{tag}.csv", "log2")):
            x = pd.read_csv(OUT_339 / "additional" / extra, index_col=0)
            if x.shape != e.shape or list(x.columns) != list(e.columns) or not x.index.equals(e.index):
                fail.append(f"339 {v}: {kind} file does not match expression shape/order")
    ann = read(OUT_339 / "GSE339279_circRNA_annotations.csv").set_index("Original_ID")
    fq = read(OUT_339 / "GSE339279_feature_QC.csv").set_index("circRNA_id")
    if not (ann.index.equals(raw.index) and fq.index.equals(raw.index)):
        fail.append("339: annotation / feature QC do not cover all published circRNAs in order")


def check_218(fail: list, info: dict) -> None:
    raw = pd.read_csv(RAW_218 / "GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz", sep="\t", index_col=0)
    e = pd.read_csv(OUT_218 / "GSE218203_expression_cleaned_RPM.csv", index_col=0)
    lg = pd.read_csv(OUT_218 / "GSE218203_expression_log2_RPM.csv", index_col=0)
    m = read(OUT_218 / "GSE218203_sample_metadata.csv").set_index("Sample_ID")
    ex = read(OUT_218 / "GSE218203_excluded_samples.csv")
    info["GSE218203"] = {"expression_shape": list(e.shape), "log2_shape": list(lg.shape), "metadata_rows": len(m),
                         "groups": m["Diagnosis"].value_counts().to_dict(), "excluded": len(ex)}
    if list(e.columns) != list(m.index) or list(lg.columns) != list(m.index) or not lg.index.equals(e.index):
        fail.append("218: expression/log2 columns != metadata rows")
    if m["Donor_ID"].duplicated().any() or e.columns.duplicated().any() or e.index.duplicated().any():
        fail.append("218: duplicate donors or IDs")
    if set(m["Cell_Type"]) != {"TCPY"} or set(m["Diagnosis"]) != {"AD", "HC"}:
        fail.append("218: non-TCPY sample or unexpected diagnosis in cohort")
    if set(ex["Sample_ID"]) & set(m.index) or len(ex) + len(m) != raw.shape[1]:
        fail.append("218: excluded and included samples overlap or do not add up")
    if e.isna().any().any() or lg.isna().any().any() or not np.array_equal(e.values, raw.loc[e.index, e.columns].values):
        fail.append("218: values differ from published RPM or contain NaN")
    ann = read(OUT_218 / "GSE218203_circRNA_annotations.csv").set_index("Original_ID")
    if not ann.index.equals(raw.index) or not set(e.index) <= set(ann.index):
        fail.append("218: annotation does not cover all published circRNAs")


def check_raw_unchanged(fail: list) -> None:
    inv = pd.read_csv(REPORTS / "dataset_inventory.csv", keep_default_na=False)
    for _, r in inv[inv["role"] == "raw (read-only)"].iterrows():
        if sha256(ROOT / r["path"]) != r["sha256"]:
            fail.append(f"raw file changed: {r['path']}")


def manifest() -> pd.DataFrame:
    rows = []
    for p in sorted(FINAL.rglob("*")):
        if not p.is_file() or p.name == "MANIFEST.csv":
            continue
        dims = ""
        if p.suffix == ".csv":
            d = pd.read_csv(p, low_memory=False)
            dims = f"{d.shape[0]} rows x {d.shape[1]} columns"
        purpose = PURPOSE.get(p.name) or (
            "Reusable script" if p.suffix == ".py" else "Report" if p.suffix == ".md" else
            "QC figure" if p.suffix == ".png" else "QC table / summary")
        rows.append({"file": str(p.relative_to(FINAL)), "purpose": purpose, "dimensions": dims,
                     "bytes": p.stat().st_size, "sha256": sha256(p)})
    return pd.DataFrame(rows)


def build_zip(files: list[str], fail: list) -> None:
    if ZIP_PATH.exists():
        ZIP_PATH.unlink()
    with zipfile.ZipFile(ZIP_PATH, "w", zipfile.ZIP_DEFLATED) as z:
        for f in files + ["MANIFEST.csv"]:
            z.write(FINAL / f, f"final_cleaned_datasets/{f}")
    with zipfile.ZipFile(ZIP_PATH) as z:
        bad = z.testzip()
        names = {n.removeprefix("final_cleaned_datasets/") for n in z.namelist()}
    if bad or names != set(files) | {"MANIFEST.csv"}:
        fail.append(f"zip check failed (bad member: {bad})")


def main() -> None:
    copy_inputs()
    fail: list[str] = []
    info: dict = {}
    check_339(fail, info)
    check_218(fail, info)
    check_raw_unchanged(fail)
    unreadable = []
    for p in FINAL.rglob("*.csv"):
        try:
            pd.read_csv(p, low_memory=False)
        except Exception as e:  # report every unreadable file
            unreadable.append(f"{p.name}: {e}")
    fail += unreadable
    result = {"passed": not fail, "failures": fail, "datasets": info}
    (REPORTS / "validation_results.json").write_text(json.dumps(result, indent=2, default=str))
    man = manifest()
    man.to_csv(FINAL / "MANIFEST.csv", index=False)
    build_zip(man["file"].tolist(), fail)
    result.update(passed=not fail, failures=fail, zip=str(ZIP_PATH.relative_to(ROOT)),
                  zip_bytes=ZIP_PATH.stat().st_size, files_in_zip=len(man) + 1)
    (REPORTS / "validation_results.json").write_text(json.dumps(result, indent=2, default=str))
    print(json.dumps(result, indent=2, default=str))
    if fail:
        raise SystemExit("VALIDATION FAILED")


if __name__ == "__main__":
    main()
