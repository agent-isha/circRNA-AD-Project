"""Step 8: build the inputs for differential expression (approved decisions U2-U7).

  * Counts: exactly recovered back-splice counts (not RPM), 83 TCPY donors.
  * Testable set (U3): >= 1 read in >= 10 AD samples AND >= 10 HC samples. Fixed once here and
    used unchanged by every model, so primary and sensitivity results cover the same circRNAs.
  * Covariates: Age, Sex, log2(PMI), RIN, Batch (U5: batch as covariate, no ComBat).
    PMI is right-skewed (1.2-48 h), so it enters on the log2 scale. Numeric covariates are
    centred and scaled so their coefficients are comparable; this does not change the AD test.
  * Detection covariate for the U6 sensitivity model: log2(number of circRNAs detected),
    computed on all 8,381 cleaned circRNAs, centred and scaled.
  * Sensitivity sample sets (U7): without the 3 PCA-flagged samples; without the 4 Braak-4 HC.

Outputs (data/intermediate/GSE218203/de_inputs/):
  counts_testable.csv     testable circRNAs x 83 samples, integer counts
  samples.csv             one row per sample: design covariates + sensitivity-set membership
  features.csv            testable circRNAs with hg19/hg38 IDs and host genes
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import INTER, PROCESSED, ensure_dirs, write_log

OUT = INTER / "de_inputs"
MIN_SAMPLES_PER_GROUP = 10


def testable_mask(counts: pd.DataFrame, diagnosis: pd.Series, min_samples: int) -> pd.Series:
    """True for circRNAs with >= 1 read in >= min_samples samples of every diagnosis group."""
    detected = counts > 0
    per_group = [detected.loc[:, diagnosis.index[diagnosis == g]].sum(axis=1) >= min_samples
                 for g in sorted(diagnosis.unique())]
    return pd.concat(per_group, axis=1).all(axis=1)


def zscore(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std(ddof=1)


def build_samples(meta: pd.DataFrame, qc: pd.DataFrame, cleaned_counts: pd.DataFrame) -> pd.DataFrame:
    s = pd.DataFrame(index=meta.index)
    s["Diagnosis"] = pd.Categorical(meta["Diagnosis"], categories=["HC", "AD"])
    s["Sex"] = meta["Sex"]
    s["Batch"] = "b" + meta["Batch"].astype(str)
    s["Age_z"] = zscore(meta["Age"])
    s["log2PMI_z"] = zscore(np.log2(meta["PMI_hours"]))
    s["RIN_z"] = zscore(meta["RIN"])
    s["log2Detected_z"] = zscore(np.log2((cleaned_counts > 0).sum(axis=0)))
    s["lib_size"] = meta["Total_mapped_reads"]
    s["Braak_Stage"] = meta["Braak_Stage"]
    s["QC_flag"] = qc["QC_flag"].reindex(s.index).fillna("")
    s["in_S2_no_PCA_flagged"] = s["QC_flag"] == ""
    s["in_S3_no_Braak4_HC"] = ~((meta["Diagnosis"] == "HC") & (meta["Braak_Stage"] >= 4))
    s.index.name = "Sample_ID"
    return s


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(PROCESSED / "GSE218203_sample_metadata.csv", index_col=0, dtype={"Batch": str})
    qc = pd.read_csv(PROCESSED / "GSE218203_sample_QC.csv", index_col=0, keep_default_na=False)
    counts = pd.read_csv(INTER / "TCPY_backsplice_counts_recovered.csv", index_col=0)[meta.index]
    cleaned_ids = pd.read_csv(PROCESSED / "GSE218203_expression_cleaned_RPM.csv", index_col=0, usecols=[0]).index
    cleaned = counts.loc[cleaned_ids]

    keep = testable_mask(cleaned, meta["Diagnosis"], MIN_SAMPLES_PER_GROUP)
    testable = cleaned.loc[keep].astype(int)
    testable.to_csv(OUT / "counts_testable.csv")

    samples = build_samples(meta, qc, cleaned)
    assert samples.drop(columns=["QC_flag"]).notna().all().all(), "missing covariate values"
    samples.to_csv(OUT / "samples.csv")

    lift = pd.read_csv(PROCESSED / "GSE218203_circRNA_hg38_liftover.csv", keep_default_na=False).set_index("Original_ID")
    hg19 = pd.read_csv(PROCESSED / "GSE218203_circRNA_annotations.csv", keep_default_na=False).set_index("Original_ID")
    feats = pd.DataFrame(index=testable.index)
    feats["Strand"] = hg19["Strand"]
    feats["Host_Gene_hg19_RefSeq"] = hg19["Host_Gene"]
    feats["hg38_ID"] = lift["hg38_ID"]
    feats["Host_Gene_hg38_Ensembl"] = lift["hg38_Host_Gene_Ensembl"]
    feats["Flags"] = hg19["Flags"]
    feats.to_csv(OUT / "features.csv")

    summary = {
        "testable_rule": f">=1 read in >={MIN_SAMPLES_PER_GROUP} AD and >={MIN_SAMPLES_PER_GROUP} HC samples",
        "cleaned_features": int(len(cleaned)), "testable_features": int(keep.sum()),
        "testable_without_hg38_ID": int((feats["hg38_ID"] == "").sum()),
        "testable_share_of_BSJ_reads": round(float(testable.values.sum() / cleaned.values.sum()), 4),
        "samples": {"all": len(samples), "S2_no_PCA_flagged": int(samples["in_S2_no_PCA_flagged"].sum()),
                    "S3_no_Braak4_HC": int(samples["in_S3_no_Braak4_HC"].sum())},
        "detected_circRNAs_vs_diagnosis_note": "log2Detected_z is used only in the U6 sensitivity model",
    }
    (OUT / "de_inputs_summary.json").write_text(json.dumps(summary, indent=2))
    write_log("08_prepare_de_inputs", [{
        "step": "DE inputs", "operation": "testable-set filter (U3) + covariate table",
        "input": "recovered counts, cleaned matrix IDs, metadata, sample QC", "output": "de_inputs/",
        "samples_before": len(meta), "samples_after": len(samples), "features_before": len(cleaned),
        "features_after": int(keep.sum()), "details": summary["testable_rule"]}])
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
