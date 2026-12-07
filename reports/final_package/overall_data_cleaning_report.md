# Overall data cleaning report — circRNAs as Alzheimer's disease biomarkers

Date: 2026-11-22. Scope: inspection → sample verification → QC → cleaning → preprocessing → final files.
**Not done here (by design):** differential expression, biomarker or feature selection, cross-dataset meta-analysis, machine learning. The datasets are cleaned independently and **not merged**.

## 1. Datasets

| | GSE339279 | GSE218203 |
|---|---|---|
| Tissue | Hippocampus (bulk) | Temporal-cortex pyramidal neurons (TCPY, laser-captured) |
| circRNA caller | CIRCexplorer3/CLEAR | CIRCexplorer2 |
| Unit | FPB (back-splice fragments per billion mapped bases) | RPM (back-splice reads per million total mapped reads) |
| Genome in IDs | GRCh38 | **hg19** (GEO says hg38; tested); hg38 IDs added by liftover |
| Counts recoverable exactly | yes | yes |
| Published shape | 5,296 × 128 | 13,401 × 197 |
| **Final cohort** | **A: 109 AD / 14 Control (123)** · **B: 101 AD / 11 Control (112)** | **43 AD / 40 HC (83)** |
| **Final features** | **5,233** (both versions) | **8,381** |
| Main limitation | labels: GEO characteristics misattached; version B diagnoses inferred | very sparse (median 329 circRNAs detected per sample) |

## 2. Verification of inputs [V]
- All required raw files exist, open, and match their recorded SHA-256 checksums (`dataset_inventory.csv`). Three GSE339279 files added later (poly(A)± and linear TPM) had no recorded checksum; theirs are now recorded.
- Raw files were only read. Script 08 re-hashes them at the end: unchanged.
- Cleaned expression values are identical, cell for cell, to the published values.

## 3. Sample verification
**GSE218203 [V].** 197 samples = 186 subjects across 5 cell types. The AD-vs-HC comparison exists only in TCPY: 83 samples, 83 different donors, 43 AD / 40 HC, matching across the matrix, the GEO series matrix and Supplementary Data S1 with 0 mismatches. 114 samples of other cell types are excluded (SNDA 104, PBMC 4, FB 3, MCPY 3); the 11 controls who also gave other cell types are counted once. Age, sex, PMI, RIN, Braak stage, batch and depth are complete.

**GSE339279 [V] / [I].** The GEO characteristics are attached to the wrong libraries for ~2/3 of the cohort (raw-read sex proves this for sex). Two label versions are delivered: **A** = GEO as published; **B** = proposed correction. B's diagnoses are an inference, not a confirmation. The versions share only 3 of their controls. See `GSE339279_preprocessing_report.md` §4.

## 4. Cleaning applied

| Operation | GSE339279 | GSE218203 |
|---|---|---|
| Samples outside the AD-vs-Control cohort | A: 5 (4 Other, 1 missing); B: 16 (4 Other, 12 unassigned) | 114 non-TCPY |
| circRNAs removed | 63 approved (46 alt-contig, 17 chrY) | 5,020 with zero reads in all 83 TCPY samples |
| circRNAs with zero reads in the cohort | 0 | (the 5,020 above) |
| Outlier samples removed | 0 (6 flagged, kept) | 0 (3 PCA-flagged + 4 Braak-4 HC flagged, kept) |
| Missing values | none | none |
| Imputation / extra normalisation / batch correction | none | none |
| Transformation | none in main files; log2 and counts in `additional/` | log2 file (0.5-read offset, approved); counts in `additional/` |

Every exclusion, flag, label change and transformation is in `<dataset>_cleaning_log.csv` (`Object_ID | Dataset | Operation | Reason | Original_Value | Final_Value`).

## 5. Why these transformations
- Both units are depth-normalised and **not** counts. Each sample's values are exact multiples of one read, so integer counts are recovered and supplied separately. Count models (limma-voom, edgeR) should use these counts with the stated library sizes; DESeq2 must never be run on FPB or RPM.
- log2 files: log2((count + 0.5) / depth) = log2(normalised value + half a read at that sample's depth). This stabilises the variance of sparse data without inventing values. No other normalisation (TMM, quantile) was applied, because neither dataset's assumptions for it were checked here.

## 6. Points for the next stage (your decisions)
1. **GSE339279 labels:** run label-dependent analyses on both versions; treat agreement as the minimum bar. Contacting the submitters (draft in `reports/GSE339279_submitter_query_draft.md`, not sent) is the only route to confirmation.
2. **Covariates:** GSE339279 controls are older and have higher RQN (both versions); GSE218203 AD has lower RIN (7.1 vs 7.8, p = 0.009) and detects fewer circRNAs. Include them, and batch, in models.
3. **Analysis filters:** none applied. For GSE218203 the approved rule for later tests is ≥ 1 read in ≥ 10 samples of each group (143 circRNAs).
4. **Cross-dataset work:** match circRNAs by hg38 coordinates (`hg38_ID` in GSE218203, `Chromosome/Start/End` in GSE339279), never by merging matrices; the two use different units, tissues and callers.
5. **ML:** samples are columns in the expression files (transpose for scikit-learn). Splits must keep each donor in one fold (already one sample per donor in both datasets). Compare against a majority-class / covariate-only baseline. With 11–14 GSE339279 controls, cross-validated estimates will be very unstable.

## 7. Files
See `MANIFEST.csv` (every file with purpose, dimensions and SHA-256) and `data_dictionary.md` (every column). Validation results: `Reports/validation_results.json`.
