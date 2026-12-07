# GSE339279 — preprocessing report (final cleaned dataset)

Date: 2026-11-22. Scripts: `Scripts/final/02_GSE339279_sample_reconciliation.py`, `03_GSE339279_cleaning.py`, `06_circrna_annotation.py`, `07_qc_visualizations.py`. Label investigation: `Scripts/GSE339279_label_investigation/` (details in `stage4_cleaning_report_interim.md` §5–5b).
Tags: **[V]** verified from the files by the scripts; **[I]** interpretation or assumption.

## 1. Inputs [V]
- `GSE339279_totalRiboM_circrnaFPB_128samples.csv`: 5,296 circRNAs × 128 libraries, human hippocampus, total rRNA-depleted RNA-seq; CIRCexplorer3/CLEAR 1.0.1 on GRCh38. SHA-256 matches the GEO download.
- GEO series matrix (426 records = 142 donors × 3 library types); label table from the raw-read investigation (`GSE339279_labels_corrected_142_total_RNA.csv`).
- No missing values, no negative or non-finite values, no duplicate circRNA IDs or sample IDs.

## 2. What the values are
- **FPB** = back-splice fragments per billion mapped bases (CLEAR's unit; GEO only says "FPB values"). [I: definition from the CLEAR method]
- **Verified:** in every library each value is an exact whole-number multiple of that library's smallest nonzero value (largest deviation 3 × 10⁻⁹). So FPB = reads × FPB_per_read, and integer back-splice counts are recovered exactly. The implied depth is 4.7–17.6 billion mapped bases per library (median 9.3). [V]
- FPB is **not** a count. It is kept unchanged in the expression files; the exact counts are supplied separately for count-based models.
- 42.5% of values are 0 = no back-splice read observed. Zeros track depth, not diagnosis (Stage 4). They are real observations, so nothing is imputed.

## 3. Identifiers, assembly, convention [V]
- Format `chrom:start-end:strand:transcript`, GRCh38. 5,199 of 5,296 circRNAs have **both** ends exactly on annotated exon boundaries, which confirms GRCh38 and a 0-based start (BED) convention.
- Strand comes from the submitter's ID (CLEAR takes it from the host transcript); it matches the host gene for all but 2. It is not inferred by us.
- Host gene: symbol known for 5,117 (3,489 distinct symbols); 79 host transcripts not found in Ensembl v108 or UCSC RefSeq → "unknown". Nothing is invented.
- Flags: 46 alternate-haplotype contigs, 17 chrY, 28 multi-locus transcript suffixes (`_N`), 0 duplicate coordinates, 2 strand differs from host, 5 outside host transcript.

## 4. Samples and the two label versions
**The label problem [V].** Sex from the raw reads (142 runs) agrees with every processed file for all 142 libraries but disagrees with the GEO sex for 34. In all 34 the reads side with the data, so the GEO characteristics are attached to the wrong libraries. A two-break shift (0 / +1 / +2 in library order) fits the raw-read sex for 141 of 142; the exception is a break-point library.

**What is NOT confirmed [I].** Sex and RQN support the shift. The corrected batch labels also associate with the data more strongly than the GEO batch labels (detected circRNAs vs batch: p = 0.0006 vs 0.086), which suggests whole rows moved. Even so, **no data can confirm the diagnosis labels**; version B diagnoses rest on the assumption that diagnosis moved with the other fields. Only the submitters can confirm it (draft note not sent).

| 128 libraries | AD | Control | Other | Missing (NA) | Unassigned | AD-vs-Control cohort |
|---|---|---|---|---|---|---|
| **Version A** — original GEO labels | 109 | 14 | 4 | 1 | — | **123** (109 AD / 14 Control) |
| **Version B** — proposed corrected | 101 | 11 | 4 | — | 12 | **112** (101 AD / 11 Control) |

- AD = AD, AD_VaD and AD_LBD pooled; `Diagnosis_detailed` keeps the subtype. Version A detail: 44 AD / 36 AD_VaD / 29 AD_LBD; version B: 39 / 36 / 26.
- **The versions disagree substantially:** only 3 of the 14 GEO controls are controls in version B. Version B's 11 controls are 3 GEO controls, 6 GEO-AD, 1 GEO-Other and 1 GEO-missing (library 1221). 15 libraries switch between AD and Control among those in both cohorts. Results that depend on the labels must be reported for both versions.
- The 12 unassigned libraries (break-point uncertainty) have no diagnosis in version B and are in neither cohort. "Other" and missing-diagnosis libraries are kept in the metadata, outside the matrices.
- One sample per donor: each library is a different donor (library number = donor number). The poly(A)± libraries of the same donors are **not** included.
- Covariates in both metadata files: age (17 censored as "90+", `Age_numeric_capped` = 90), sex, RQN, batch (7 plates), depth, sex from raw reads. With version A labels, 32 of the 128 GEO sex labels contradict the reads; with version B, none.

## 5. Quality control (all 128 libraries; labels not used) [V]
- Back-splice reads per library 9,442–72,894 (median 22,873); detected circRNAs 1,477–4,003 (median 3,092); median Spearman correlation to the other libraries 0.38–0.60 (median 0.54).
- PCA on log2 values of the 2,794 circRNAs detected in ≥ 50% of libraries: PC1 12.5%, PC2 5.7%. PC2 differs by batch (p < 0.001 in both versions).
- **Flagged and retained (robust z beyond ±3.5):** 1220 (low detection, low correlation, PC1 extreme), 1211 (low detection), 1204 and 1223 (high total reads), 1021 and 1221 (PC3 extreme). None is removed; they are listed for sensitivity analyses.
- Feature QC: every circRNA is detected in ≥ 26% of libraries (the submitter pre-filtered rare circRNAs). 131 have an extreme maximum FPB (flag only); none is dominated by a single library.
- **Confounding** (`qc_figures_and_tables/confounding_and_batch_tests.csv`):

| | Version A | Version B |
|---|---|---|
| Age, AD vs Control | 80 vs 87.5, p = 0.010 | 80 vs 85, p = 0.037 |
| RQN, AD vs Control | 5.2 vs 6.8, p = 0.010 | 4.9 vs 6.9, p = 0.0009 |
| Aged 90+ | 9/109 vs 7/14, p = 0.0003 | 11/101 vs 5/11, p = 0.009 |
| Sex | p = 0.51 | p = 0.70 |
| Batch × diagnosis | p = 0.70 | p = 0.34 |
| Detected circRNAs | p = 0.24 | p = 0.23 |

Controls are older and have better RNA quality in both versions: age and RQN must be covariates in later models. Batch is not confounded with diagnosis but affects expression (PC2), so it should also be a covariate. No batch correction was applied.

## 6. Cleaning applied
| Step | Version A | Version B |
|---|---|---|
| Published | 5,296 × 128 | 5,296 × 128 |
| Remove approved Stage 4 exclusions: 46 alt-contig + 17 chrY circRNAs | −63 | −63 |
| Keep AD-vs-Control cohort | 123 libraries | 112 libraries |
| Remove circRNAs with zero reads in every cohort library | 0 | 0 |
| **Final** | **5,233 × 123** | **5,233 × 112** |

- chrY circRNAs were excluded because they encode sex (cohort ~75% male); alt-contig circRNAs may duplicate primary-assembly loci. Both exclusions were approved on 2026-11-19 and are logged per circRNA.
- Values are not changed: the cleaned FPB matrices equal the published values cell for cell (checked in script 08).
- No outlier removal, imputation, extra normalisation or batch correction. No detection threshold was applied; the choice of an analysis filter belongs to the analysis stage.

## 7. Files (`GSE339279/`)
- Expression (circRNAs × samples, FPB): `GSE339279_expression_original_labels.csv` (5,233 × 123), `GSE339279_expression_proposed_corrected_labels.csv` (5,233 × 112).
- Metadata (all 128 libraries, `Included_in_AD_vs_Control` marks matrix columns): `GSE339279_metadata_original_labels.csv`, `GSE339279_metadata_proposed_corrected_labels.csv`.
- `GSE339279_circRNA_annotations.csv`, `GSE339279_sample_QC.csv`, `GSE339279_feature_QC.csv`, `GSE339279_excluded_samples.csv` (5 in A, 16 in B), `GSE339279_cleaning_log.csv`.
- `additional/`: exact integer counts and log2((count + 0.5) / mapped Gb) for each version (same shape as the FPB files). Use counts for count models (e.g. limma-voom); never use FPB as counts.
- `qc_figures_and_tables/`: 5 figures, confounding/batch tests, reconciliation checks, summaries.

## 8. Limitations
1. Version B diagnoses are **inferred**, not confirmed. Use version A and version B side by side; prefer conclusions that hold in both.
2. Only 11–14 controls: AD-vs-Control comparisons in this dataset have very low power, and controls differ from AD in age and RQN.
3. Age is censored at 90+.
4. 12 libraries can't be labelled in version B; if the submitters provide the true labels, they can be added back.
5. 14 donors in the GEO metadata have no circRNA data (removed by the submitter; reason unknown).
