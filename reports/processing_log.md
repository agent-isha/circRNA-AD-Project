# Processing log

Append one entry per step. Never edit past entries.

## 2026-11-19 — Stage 3: download and inspection

- **Input:** `data/raw/GSE339279/GSE339279_series_matrix.txt`, `data/raw/GSE339279/GSE339279_totalRiboM_circrnaFPB_128samples.csv` (read-only; checksums in `data/raw/GSE339279/MANIFEST.md`)
- **Script:** `scripts/01_inspect_dataset.py`
- **Software:** Python 3.13.9, pandas 2.3.3, numpy 2.3.5, scipy 1.16.3, matplotlib 3.10.6, seaborn 0.13.2
- **Method:** parse metadata; run format, duplicate, missingness and detection checks; test whether FPB values are integer multiples of each sample's minimum value
- **Parameters:** none (no filtering)
- **Samples:** 128 → 128 · **Features:** 5,296 → 5,296 · **Exclusions:** none
- **Outputs:** `data/metadata/GSE339279_metadata_parsed_all_426_libraries.csv`, `results/quality_control/stage3_inspection/*` (summary JSON, per-sample/per-feature tables, cross-tabs, 4 figures), `reports/stage3_inspection_report.md`
- **Observations:** no NaNs; 42.5% zeros (= undetected); counts exactly recoverable from FPB; controls older and higher RQN than AD; 61 non-standard IDs (alt contigs or multi-locus); 14 metadata donors absent from the matrix.

## 2026-11-19 — Stage 4 (interim): counts, sample/feature QC, annotation, zeros, label check

- **New downloads (official sources):**
  - `data/annotation/Homo_sapiens.GRCh38.108.gtf.gz` (Ensembl v108; BSD sum 31848 52840 matches Ensembl CHECKSUMS; sha256 1ae26267…57e8)
  - `data/annotation/ncbiRefSeq.txt.gz` (UCSC hg38; sha256 7d87cce7…1611)
  - GEO QC files in `data/raw/GSE339279/` (read-only): totalRiboM_linearTPM (sha256 b0ae6274…c036), polyAplus_linearTPM (baaba2d4…09cb), polyAminus_circrnaFPB (9ffae503…1311)
- **New software:** conda env `circrna-r`: R 4.4.3, limma 3.62.1, edgeR 4.4.0 (user approved 2026-11-19). scikit-learn 1.7.2 used for the PCA/CV check.
- **Scripts:** `02_clean_qc.py`, `02b_sex_concordance.py`, `02c_label_alignment_check.py` (seed 0)
- **Samples:** 128 → 123 (excluded Other ×4, NA ×1; approved) · **Features:** 5,296 → 5,233 (excluded 46 alt-contig, 17 chrY; approved)
- **Outputs:** `data/intermediate/01_*`, `data/intermediate/02_bsj_counts_qc_5233x123.csv`, `data/metadata/sample_metadata_clean_123.csv`, `data/annotation/circRNA_annotation_5296.csv`, `results/quality_control/stage4_cleaning/*`
- **Bug fixed during the run:** the multi-locus suffix regex matched the underscore inside RefSeq accessions. After the fix, 1,622 RefSeq IDs are annotated (was 26).
- **Finding:** GEO metadata appears offset from the expression columns after ~library 1039 (+1) and after library 1082 (+2). Supported by sex (4 data sources) and RQN. Stage 4 paused before filtering; user decision needed.

## 2026-11-19 — Dataset search and study design (no data changes)

- **Scope:** GEO/SRA/PubMed/PMC/ENCODE search and verification only. Nothing downloaded into `data/`, merged, normalized or modified. Proposed GSE339279 labels not applied.
- **Remote header-only reads (nothing saved):** GSE218203 matrix header (≤ 30 KB), GSE248417 circRNA workbook header (1.6 MB of 34 MB via HTTP range), GSE248417 gzip magic bytes.
- **Screened:** 601 unique GEO series (5 searches), classified from sample records; 97 examined by hand.
- **Outputs:** `reports/dataset_reliability_and_candidates.md` (Task 1), `reports/final_dataset_comparison_and_study_design.md`, `reports/final_dataset_comparison.csv` (36 candidates), `reports/geo_screening_all_series.csv` (601 series).
- **Corrections made during this work:** GSE104704 is single-end ~75 bp (not paired-end ~150 bp as stated in the first response). Three author names were corrected after PubMed verification (Arizaca Maquera 2023, Bigarré 2021, Gao 2024).

## 2026-11-19 — Cohort verification, overlap and ID harmonization (no data changes)

- **Remote reads (in memory; nothing saved):** GSE218203 matrix header; GSE218203 Supplementary Data 1 (3.2 MB metadata workbook); GSE248417 workbook header + shared strings (IDs/coordinates/column names, 1.6 MB of 34 MB); GSE248417 paper Table S1 (30 KB docx).
- **Key verified findings:** GSE218203 TCPY = 83 unique donors (197 samples = 186 subjects; AD only in TCPY); covariates complete in Supp Data S1; RIN lower in AD. GSE248417: 98/98 columns map to GSMs, but `C8202_7603` matches two Table S1 controls and AD8655 is missing, so 49 AD / 48 single-donor controls; race/ethnicity separated by group (p = 3e-10). GSE248417 `Chr:start-end` is GRCh38 with the same start convention as GSE339279 (3,343 exact matches, 0 at ±1 bp). GSE218203 start convention not yet verified.
- **Outputs:** `reports/cohort_overlap_and_identifier_harmonization.md`, `reports/recommended_download_list.md`; updated `reports/final_dataset_comparison_and_study_design.md` (§0) and `reports/final_dataset_comparison.csv`.

## 2026-11-19 — Download GSE218203 (Step 1 of the download list)

- **Downloaded to** `data/raw/GSE218203/` (read-only): circRNA normRPM matrix, series matrix, Supplementary Data 1–7 (xlsx). Checksums and links in `data/raw/GSE218203/MANIFEST.md`.
- **Checks:** gzip/zip integrity passed; matrix 13,401 circRNAs × 197 samples, no ragged rows, negatives or duplicate IDs; 83 TCPY columns (43 AD / 40 HC).
- **Correction:** the matrix has 13,401 rows, not the ~11,039 I had guessed; reports updated.
- **Not done:** no filtering, normalization, ID harmonization or analysis.

## 2026-11-19 — GSE218203 preprocessing (validation cohort)

- **Scripts:** `scripts/GSE218203/01_inspect_files.py` … `06_generate_report.py` (+ `common.py`); full rerun verified; raw checksums unchanged.
- **New download:** `data/annotation/hg19/ncbiRefSeq.txt.gz` (UCSC hg19 RefSeq, SHA-256 25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238), used to test the matrix's genome build.
- **Findings:** values are RPM = BSJ reads × 1e6 / total_mapped_reads (exact; counts recoverable). **circRNA IDs are hg19, 0-based start (95.4% both-end exon matches), not hg38 as GEO states.** 83 TCPY donors (43 AD / 40 HC) reconciled with 0 mismatches across matrix, GEO and S1.
- **Samples:** 197 → 83 (114 non-TCPY excluded). **Features:** 13,401 → 8,381 (5,020 with zero reads in all TCPY samples).
- **Outputs:** `data/processed/GSE218203/` (9 files), `reports/GSE218203_preprocessing_report.md`, `results/quality_control/GSE218203/`.
- **Not done:** liftover, DE, candidate selection, batch correction.

## 2026-11-19 — GSE218203 approved decisions + hg19 → hg38 liftover

- **Approved by user:** §10 recommendations U1–U9 (recorded in `reports/GSE218203_preprocessing_report.md` §11). U6 (detection-depth covariate) had no recommendation and stays open.
- **New download:** `data/annotation/liftover/hg19ToHg38.over.chain.gz` (UCSC; SHA-256 5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d).
- **New code:** `scripts/GSE218203/liftover.py`, `07_liftover_hg38.py`, `tests/test_liftover.py` (8 tests pass).
- **Result:** 13,111 lifted; 251 span_changed (249 on hg38 exon boundaries; proposed P1 to accept them); 39 failed. Lifted set keeps all hg19 exon-boundary matches in hg38.
- **Output:** `data/processed/GSE218203/GSE218203_circRNA_hg38_liftover.csv`. Expression matrices unchanged.
- **Not done:** DE, cross-dataset matching, circBase check of CDR1as.
- **P1 approved and applied (same day):** `span_changed` circRNAs whose two hg38 ends sit on exon boundaries of one gene also get an `hg38_ID` (249). Final: 13,360 / 13,401 with hg38_ID (8,357 / 8,381 in the cleaned matrix); 41 without (39 failed, 2 span_changed off exons). Column `hg38_ID_Rule` records U1 vs P1.

## 2026-11-19 — GSE218203 differential expression (AD vs HC, TCPY)

- **Scripts:** `scripts/GSE218203/08_prepare_de_inputs.py`, `09_limma_voom_de.R` (conda env circrna-r), `10_summarize_de.py`; tests `tests/test_de_helpers.py` (10/10 tests pass in total).
- **Design:** limma-voom on recovered counts, lib.size = total mapped reads; `~ Diagnosis + Age + Sex + log2PMI + RIN + Batch`; 143 testable circRNAs (U3). U6 applied as proposed default (detection covariate only in sensitivity model S1).
- **Result:** 0 circRNAs at FDR < 0.05 in the primary model (11 nominal vs ~7 expected); S2/S3 also 0; S1 1 (BPTF circRNA, not supported by Mann–Whitney p = 0.12). Median 95% CI width 1.6 log2 units.
- **Report:** `reports/GSE218203_DE_report.md`. Not done: candidate selection, cross-dataset matching, ML.

## 2026-11-19 — GSE339279 label fix (raw-read sex check + corrected labels)

- **New downloads (metadata/annotation only):** ENA run table `data/metadata/GSE339279_sra/ena_read_runs_PRJNA1498080.tsv` (426 runs); BioSample XML/CSV for the 142 total-RNA samples; Ensembl GRCh38 masked genomic sequence of XIST, 7 chrY genes and 7 chrX homologs (`data/annotation/sex_markers/`). Raw reads were streamed (~20 MB per run, 142 runs) and not saved.
- **Scripts:** `scripts/02d_raw_read_sex_check.py`, `02e_compare_read_sex.py`, `02f_batch_age_alignment_check.py`, `02g_write_corrected_labels.py`; tests `scripts/tests/test_raw_read_sex_check.py` (4 pass).
- **Result:** raw reads agree with processed files 142/142 and with GEO sex 108/142; all 34 GEO discordances side with the processed data → GEO characteristics misattached. Proposed mapping matches raw reads 141/142 (exception is a break-point library).
- **Corrected labels written to new files** (originals untouched): circRNA matrix 101 AD / 11 Control / 12 unassigned / 4 excluded. Diagnosis correction assumes whole rows shifted (not testable; batch and age uninformative).
- **Draft submitter note:** `reports/GSE339279_submitter_query_draft.md` (not sent).

## 2026-11-22 — Final cleaned datasets package (both datasets; no DE/ML)

- **Scripts:** `scripts/final/01_project_inventory.py` … `08_final_validation.py` (+ `final_common.py`, `run_steps.py`, tests `scripts/final/tests/`; 19 unit tests pass across the project). Full 01→08 rerun verified.
- **GSE339279:** version A (GEO labels) 5,233 × 123 (109 AD / 14 Control); version B (proposed corrected, inferred) 5,233 × 112 (101 AD / 11 Control; 12 unassigned, 4 Other kept outside). 63 approved circRNA exclusions; no zero-in-cohort features; 6 QC-flagged libraries retained. Only 3 controls are shared between versions.
- **GSE218203:** 8,381 × 83 (43 AD / 40 HC); outputs re-generated by the verified step scripts and exported.
- **Output:** `final_cleaned_datasets/` (MANIFEST.csv, Reports/, Scripts/) and `final_cleaned_datasets.zip` (84 files, 13.4 MB). Validation passed: values identical to published, IDs consistent, labels match their scenario, raw files unchanged.

## 2026-11-22 — Research pipeline: DE, cross-dataset validation, feature selection, ML

- **Scripts:** `scripts/research/01_verify_inputs.py` … `11_package_results.py` (+ `research_common.py`, `ml_components.py`; 4 new tests; 23 project tests pass).
- **DE:** GSE218203 0 FDR<0.05 (main, Braak-4 sensitivity); GSE339279 A 1 (SULF2), B 0. Label-robust frozen panel of 10 (all down in AD), frozen before GSE218203 labels were used.
- **Cross-dataset:** 3,287 circRNAs match exactly by GRCh38 coordinates (0 at ±1 bp). HOMER1 circRNA lower in AD in both datasets (GSE218203 P = 0.041); 9 candidates unmeasurable in GSE218203.
- **ML (nested CV 5x5 outer, 4 inner):** selected Elastic-Net LR AUC 0.719 ± 0.023, balanced acc 0.638, sens 0.647, spec 0.630; full-procedure permutation p = 0.005; covariates-only AUC 0.597. Final model (139 circRNAs) saved, untested externally.
- **Outputs:** `final_research_results/`, `biomarker_discovery_results.zip`, `machine_learning_results.zip`, `complete_research_results.zip` (all verified).

## 2026-12-01 — Web app: connection fix, diagnostics, tests, pipeline verification

- **Root causes:** the Vite proxy defaulted to `127.0.0.1:8000` while the backend ran on 8002 → ECONNREFUSED; Vite turns a refused proxy connection into an empty HTTP 500, which the page showed as "Could not load the model". The model itself loaded fine (`/api/model` returned 200 on 8002).
- **Fix:** one port setting in `webapp/dev.env` read by `vite.config.js` and the new start scripts; the proxy returns a clear 502 when the backend is down; CORS allows any localhost dev port.
- **Backend:** model loaded once at startup with 10 recorded artifact checks (checksum, steps, feature count/order, scaler, template, transform); failures give 503 with the reason; tagged logs; `/api/diagnostics`, `/api/pipeline-status`; dev-only (`CIRCRNA_DEV_TOOLS=1`, localhost, header) test runner and report links. Constant-profile Spearman now returns 0 instead of NaN.
- **Tests:** backend 94 passed (2 third-party deprecation warnings), frontend 17 passed, production build OK.
- **Verification:** `verify_pipeline.sh` 8/8 stages Completed: dataset checksums match MANIFEST, app transform reproduces the cleaned log2 matrix (max diff 4e-16), app model byte-identical to the research model, app inference = saved pipeline on all 83 donors (max diff 2e-16), card metrics = model_comparison.csv. No research file was modified; nothing was retrained.
