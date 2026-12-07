# GSE218203: preprocessing report (inspection, reconciliation, annotation, QC, cleaning)

**Date:** 2026-11-19 · **Role:** independent validation cohort (TCPY neurons) · **Status:** stopped before any differential expression, as instructed.
**Scripts:** `scripts/GSE218203/01_…06_*.py` (+ `common.py`). Rerun them in order; they only read `data/raw/GSE218203/`.
**Machine-readable facts:** `results/quality_control/GSE218203/06_report_facts.json`; file inventory with SHA-256: `06_file_inventory.csv`.

Legend: **[V]** verified from the files · **[R]** reported by the paper or GEO, not re-derivable · **[A]** assumption / decision · **[U]** unresolved, needs your approval.

---

## 1. Source files
The files in `data/raw/GSE218203/` are read-only. Your Downloads copies are byte-identical (SHA-256), so nothing was re-copied.

| File | What it contains [V] |
|---|---|
| `GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz` | **13,401 rows (circRNAs) × 197 columns (samples)**. First column `transcript` holds IDs like `chr1_10032075_10041228`. Float values, no NaN, no negatives, no duplicate rows or columns; 97.8% zeros |
| `GSE218203_series_matrix.txt.gz` | GEO metadata for 197 GSMs: `disease state`, `cell type`, `batch`, `replicate`, `source sampleid` (= matrix column name), `source subjectid`, protocols. States "Assembly: hg38" |
| `41467_2023_40348_MOESM4_ESM.xlsx` | Supplementary Data 1–7 of Dong et al. 2023. **Sheet S1** has 197 rows × 26 columns: DX, SUBJECT_ID, SOURCE_SUBJECT_ID, AGE, SEX, PMI, Lewy body stage, AD Braak stage, SAMPLE_ID, SOURCE_SAMPLE_ID, CELL, BATCH, REPLICATE, RIN, md5sums, read counts (sequenced, clean, **total_mapped_reads**, unique mappers), mappability, % back-spliced reads |

**Not available anywhere** [V]: race/ethnicity, APOE, CERAD, cause of death, brain-bank per donor. In Sheet S1 overall, PMI is text "NA" for 7 samples and Braak is blank for 20; **none of these are TCPY samples**.

## 2. What the expression values are [V]
- The values are **RPM = back-splice reads × 10⁶ / `total_mapped_reads` (Sheet S1)**.
- Proof: in every one of the 197 samples, the smallest nonzero value × total mapped reads ÷ 10⁶ = **1.000**, and every nonzero value is an exact integer multiple of it (largest deviation 4.6 × 10⁻¹¹).
- So the values are already library-size normalized (not TPM, not FPB), and **integer back-splice counts are recoverable exactly** as `RPM × total_mapped_reads / 10⁶`. The counts were saved to `data/intermediate/GSE218203/TCPY_backsplice_counts_recovered.csv`.
- **The RPM values were not treated as counts.** The counts are a separate, exact reconstruction, used here only for QC metrics and the log transform. No DESeq2 or other re-normalization was applied.

## 3. Sample reconciliation [V]
- All 197 matrix columns appear in both GEO and Sheet S1. **0 mismatches** in donor ID, cell type, diagnosis (S1 vs GEO vs the column-name prefix) or batch. No donor carries two diagnoses.
- **197 samples = 186 subjects:**
  - SNDA 104
  - **TCPY 83**
  - MCPY 3
  - PBMC 4
  - FB 3
- AD exists only in TCPY.
- **Cohort = 83 TCPY samples = 83 unique donors: 43 AD, 40 HC.** All are `rep1`, with no duplicate donors.
- **11 TCPY donors (all HC) also have SNDA samples.** Only their TCPY sample is used; SNDA is excluded, so they are not double-counted.
- **Excluded: 114 non-TCPY samples** (SNDA 104, PBMC 4, FB 3, MCPY 3), listed in `GSE218203_excluded_samples.csv`. **No TCPY sample was excluded.**
- Reconciliation table (`Sample_ID | Donor_ID | Cell_Type | Diagnosis | Age | Sex | PMI | RIN | Braak_Stage | Batch | Included | Exclusion_Reason` + extras):
  - all 197 samples: `data/intermediate/GSE218203/sample_reconciliation_all_197.csv`
  - the 83 included: `GSE218203_sample_metadata.csv`
- **None of the 83 is missing** age, sex, PMI, RIN, Braak or batch.

## 4. circRNA identifiers and annotation
### 4.1 Genome build: GEO says hg38, but the data are hg19 [V]
The build and convention were tested empirically, as the fraction of circRNAs whose two back-splice ends both sit on exon boundaries of the same gene:

| Annotation | Start convention | Both ends on same-gene exon boundaries |
|---|---|---:|
| **UCSC ncbiRefSeq hg19** | **0-based** | **12,790 / 13,401 (95.4%)** |
| Ensembl v108 hg38 | 0-based | 66 (0.5%) |
| UCSC ncbiRefSeq hg38 | 0-based | 65 (0.5%) |
| any | 1-based | ≤ 1 |

- **Conclusion:** the IDs are **hg19 (GRCh37) coordinates with BED-style 0-based starts** (end = exon end), **despite GEO's "Assembly: hg38"**.
- To test this I downloaded the UCSC hg19 RefSeq table into `data/annotation/hg19/ncbiRefSeq.txt.gz` (4.6 MB; SHA-256 `25d7be98…3238`). It is annotation only, used because no hg19 resource was in the project.
- **Consequence:** these IDs **cannot be matched directly** to GSE339279 or GSE248417 (both GRCh38). A liftover is required first (§10, U1).

### 4.2 Annotation table (`GSE218203_circRNA_annotations.csv`, 13,401 rows)
- **Columns:** `Original_ID, Chromosome, Start (0-based), End, Strand, Genome_Assembly, Host_Gene, Annotation_Status, Annotation_Source, Overlapping_Genes, Span_bp, Flags, Coordinate_Convention, Retained_in_cleaned_matrix, Removal_reason`.
- **Strand and host gene are assigned only when both ends sit on exon boundaries of the same gene(s).** Otherwise they are `unknown`. Nothing was guessed.

| | All 13,401 | Retained 8,381 |
|---|---:|---:|
| Both ends on exon boundaries of one gene | 12,669 | 8,041 |
| Both ends on boundaries, several genes, same strand (flag `one_to_many_genes`) | 121 | 73 |
| Opposite-strand ambiguity (`ambiguous_strand`) | 0 | 0 |
| One end on an exon boundary | 163 | 101 |
| Inside gene(s), no boundary match | 421 | 151 |
| Intergenic / unannotated | 27 | 15 |
| Strand +/−/unknown | 6,459 / 6,331 / 611 | 4,109 / 4,005 / 267 |
| Flag `overlapping_genes_on_both_strands` | 73 | 61 |
| chrY non-PAR / PAR | 19 / 5 | 9 / 3 |
| Duplicate coordinates | 0 | 0 |

- **Host genes:** 3,941 unique, from RefSeq gene symbols. There are no stable gene IDs because UCSC hg19 RefSeq has none.
- Features without a host gene were **not removed**.

## 5. Quality control (83 TCPY samples) [V]
### 5.1 Sample level (`GSE218203_sample_QC.csv`; figures in `results/quality_control/GSE218203/04_qc/`)

| Metric | Median (range) |
|---|---|
| Total mapped reads | 62.7 M (43.3–111.4 M) |
| Back-splice reads per sample | 3,097 (1,030–5,507) |
| circRNAs detected (≥ 1 read) | 329 (79–679) |
| Zero fraction | 0.975 (0.949–0.994) |
| Median Spearman correlation to other samples (on 38 well-detected circRNAs) | 0.29 (0.10–0.44) |

- **The data are extremely sparse.** About 3,100 back-splice reads per sample spread over 8,381 circRNAs. This is expected for ~300 laser-captured neurons and 7–8 ng amplified RNA [R], and it is the main limitation of this cohort.
- **PCA** (log-CPM of the 38 circRNAs detected in ≥ 50% of samples; exploratory only):
  - PC1 explains 21%. It tracks detection depth (ρ = 0.89 with detected circRNAs; ρ = 0.53 with back-splice reads) and RIN (ρ = 0.35).
  - PC1 also differs by diagnosis (p = 0.010) and batch (p = 0.0004).
  - PC3 differs by diagnosis.
  - No visible batch or sex clusters (fig3).
- **Outlier flags** (robust z > 3.5; flagged, **all retained**). The evidence is PCA position only; their read depth and detection are within range, so no technical failure is evident.
  - AD_MGH1673_TCPY_11_rep1: PC1 extreme
  - AD_MGH1745_TCPY_11_rep1: PC3 extreme
  - HC_BN11-93_TCPY_11_rep1: PC3 extreme. It is also one of the four Braak-4 controls.
- One AD sample has unusually high depth (111 M mapped reads) but normal back-splice totals. Not flagged.
- **Sex check** (chrY non-PAR circRNA reads):
  - All 52 recorded females have 0 chrY reads, so there are **no contradictions**.
  - 15 of 31 recorded males also have 0, consistent with sparsity rather than mislabelling.
  - The check has **low sensitivity**. Recorded sex is accepted as given.

### 5.2 Feature level (`GSE218203_feature_QC.csv`, all 13,401)

| Item | Count |
|---|---:|
| Missing values | 0 |
| Duplicate IDs | 0 |
| **Zero reads in all 83 TCPY samples** (detected only in other cell types) | **5,020** |
| Detected in exactly 1 TCPY sample | 4,363 |
| Detected in ≥ 10% / ≥ 25% / ≥ 50% / ≥ 90% of samples | 608 / 169 / 38 / 2 |
| ≥ 90% of a feature's reads in one sample (≥ 2 samples detected) | 186 |
| Extreme max RPM (robust z > 3.5 on log10 max) | 5 |

- **The most abundant feature is `chrX_139865339_139866824`.** It is detected in 83/83 samples with **74,725 reads (~27% of all TCPY back-splice reads)** and has no RefSeq host gene. Its coordinates coincide with what I recall as circBase hsa_circ_0001946 (**CDR1as / ciRS-7**), the known highly abundant brain circRNA. That identity is from memory and **not verified against circBase** [A].
  - It is retained.
  - Because one feature takes ~27% of the reads, any normalization based on the **circRNA** library size would be distorted by it. That is another reason the study's mapped-read denominator is preferable.
- The other extreme-max features (CCAR1, SATB2, PWWP2A, TRPS1) are mostly dominated by 1–2 samples. They are flagged and retained.

## 6. Confounding and batch [V]
`04_qc/confounding_tests.csv` (AD vs HC, Mann–Whitney / Fisher):

| Variable | AD median (IQR) | HC median (IQR) | p |
|---|---|---|---:|
| Age | 82 (75–87.5) | 85 (76–88) | 0.52 |
| PMI (h) | 3 (3–5) | 3 (2.3–5) | 0.42 |
| **RIN** | **7.1 (6.55–7.85)** | **7.8 (7.15–8.33)** | **0.009** |
| Mapped reads | 62.3 M | 63.1 M | 0.26 |
| Back-splice reads | 3,201 | 3,033 | 0.42 |
| **circRNAs detected** | **296** | **370** | **0.030** |
| % back-spliced reads | 0.030 | 0.030 | 0.54 |
| Sex (F/M) | 29/14 | 23/17 | 0.37 |
| Batch (10/11) | 18/25 | 18/22 | 0.83 |
| Braak | 6 (5.5–6) | 1 (1–2) | defines diagnosis |

- **Batch is balanced across diagnosis.** But batch 10 vs 11 differs in age (86 vs 80, p = 0.002), PMI (3 vs 4 h, p = 0.006) and circRNAs detected (379 vs 276, p = 0.0006). Batch should therefore be a **model covariate**. **No batch correction was applied** (§10, U5).
- **RIN is lower in AD** and is associated with PC1/PC2, so it must be a covariate.
- **Fewer circRNAs are detected in AD.** This could be biology (neuronal circRNA loss) or technical (lower RIN). It cannot be separated at this stage (U6).
- **HC with Braak stage 4** (retained; sensitivity analysis to exclude them later):
  - HC_BN08-40_TCPY_11_rep1 (76 M, RIN 6.6)
  - HC_BN11-04_TCPY_11_rep1 (88 F, 7.8)
  - HC_BN11-15_TCPY_11_rep1 (86 M, 7.7)
  - HC_BN11-93_TCPY_11_rep1 (82 M, 7.9; also PCA-flagged)
  - All four are batch 11.

## 7. Missing values and duplicates [V]
- **Expression:** no missing values in any matrix. Zeros mean "no back-splice read observed" (undetected), not missing, so they were **not imputed**.
- **Metadata:** complete for all 83 included samples. Missing values exist only among excluded samples (7 PMI, 20 Braak, 87 Lewy-body stage) and are stored as missing, never filled.
- **Duplicates:** no duplicate sample IDs, donor IDs within TCPY, circRNA IDs or coordinates.
- **Ambiguities:** 121 one-to-many host-gene matches and 73 circRNAs overlapping genes on both strands are **flagged, not resolved**.

## 8. Cleaning and transformation
Every operation is in `GSE218203_cleaning_log.csv`.

| # | Operation | Samples | circRNAs | Justification |
|---|---|---|---|---|
| 1 | Export published matrix unchanged | 197 | 13,401 | Keep the original as CSV |
| 2 | Keep TCPY AD/HC samples | 197 → **83** | 13,401 | Only TCPY has AD; other cell types are a different comparison |
| 3 | Drop circRNAs with 0 reads in all 83 | 83 | 13,401 → **8,381** | No information or variance in this cohort |
| 4 | log transform (separate file) | 83 | 8,381 | See below |

**No other filtering was applied.** Detection filters for analysis are a decision (U3). The table shows what each candidate rule would keep; none was applied:

| Candidate rule | circRNAs kept |
|---|---:|
| ≥ 1 read in ≥ 10% of samples | 608 |
| ≥ 2 reads in ≥ 10% | 470 |
| ≥ 1 read in ≥ 25% | 169 |
| ≥ 1 read in ≥ 10 samples of *each* group | 143 |
| ≥ 1 read in ≥ 50% | 38 |
| edgeR `filterByExpr` defaults (library = mapped reads) | 12 |

**Transformation** [A, needs approval]: `log2((count + 0.5) / (total_mapped_reads + 1) × 10⁶)`.
- This is limma-voom's log-CPM, using the exactly recovered counts and the study's own denominator.
- It equals `log2(RPM + 0.5 read's worth)` to within 3 × 10⁻⁸.
- Zeros map to a sample-specific floor (−7.8 to −6.4) reflecting each sample's detection limit.
- Why this offset rather than `log2(RPM + 1)`: RPM values here are tiny (median nonzero 0.04), so `+1` would crush almost all variation. A half-read pseudocount is the standard choice for count-derived CPM.
- The original and cleaned RPM matrices are kept unchanged.

## 9. Files generated
**`data/processed/GSE218203/`:**

| File | Shape (rows × columns incl. ID column) |
|---|---|
| `GSE218203_expression_original_RPM.csv` | 13,401 × 198 (as published) |
| `GSE218203_expression_cleaned_RPM.csv` | 8,381 × 84 (RPM, unchanged values) |
| `GSE218203_expression_log2_RPM.csv` | 8,381 × 84 (voom-style log-CPM) |
| `GSE218203_sample_metadata.csv` | 83 × 24 |
| `GSE218203_circRNA_annotations.csv` | 13,401 × 15 |
| `GSE218203_sample_QC.csv` | 83 × 23 |
| `GSE218203_feature_QC.csv` | 13,401 × 23 |
| `GSE218203_excluded_samples.csv` | 114 × 6 |
| `GSE218203_cleaning_log.csv` | 8 operations |

**`data/intermediate/GSE218203/`:**
- `sample_reconciliation_all_197.csv`
- `TCPY_backsplice_counts_recovered.csv` (13,401 × 83 integer counts)
- per-script log parts

**`results/quality_control/GSE218203/`:**
- `01_inspection/` (summary, S1 field dictionary, RPM definition check)
- `02_reconciliation/`
- `03_annotation/` (build/convention test)
- `04_qc/` (6 figures, confounding, batch and PC-association tables, summary)
- `05_cleaning_summary.json`
- `06_report_facts.json`
- `06_file_inventory.csv`

**`data/annotation/hg19/ncbiRefSeq.txt.gz`:** new annotation download.

## 10. Unresolved issues needing your approval
- **U1. Genome build.** The matrix is hg19, not hg38 as GEO states.
  - Before any matching with GSE339279/GSE248417 (GRCh38), lift coordinates over with the UCSC `hg19ToHg38` chain.
  - Accept a circRNA only if both ends lift over and the span is unchanged.
  - Needs the chain file (~1 MB download) plus either a small liftover script or a new dependency (`pyliftover`).
- **U2. Counts vs RPM for differential expression.** Exact counts make **limma-voom with library size = total mapped reads** possible; that is my recommendation. The alternative is limma on the log-CPM file without voom weights. Neither uses DESeq2 on RPM.
- **U3. Analysis-time detection filter.** The choice changes how many circRNAs are testable (12–608, table above). For *validation* of a pre-specified list, I recommend requiring **≥ 1 read in ≥ 10 samples of each group (143 circRNAs)** and reporting any candidate that fails it as "not measurable in this cohort" rather than "not replicated".
- **U4. log-CPM offset.** Approve the 0.5-read pseudocount, or ask for another (e.g. a constant offset).
- **U5. Batch.** Recommend batch as a covariate, **no ComBat**: batch is balanced with diagnosis but tied to age, PMI and detection, and the data are too sparse for ComBat's assumptions.
- **U6. Detection depth in AD.** Fewer circRNAs are detected in AD (p = 0.03). Decide whether models include RIN only, or RIN plus a detection/depth covariate. That covariate may absorb real biology (neuronal circRNA loss).
- **U7. Three PCA-flagged samples and four Braak-4 controls.** All are retained. Approve the planned sensitivity analyses (excluding each set) rather than exclusion.
- **U8. CDR1as/ciRS-7 identity** of `chrX_139865339_139866824` is unconfirmed. Verify it against circBase when annotating against GRCh38.
- **U9. Sex can't be checked reliably from circRNAs** in this cohort. Recorded sex is used as given. GEO doesn't provide linear-RNA data that would allow an XIST/chrY check, except by reprocessing the public FASTQs.

## 11. Decisions approved on 2026-11-19
The user approved the recommendations in §10. Recorded here so the analysis stage applies them as written.

| # | Approved decision | Status |
|---|---|---|
| U1 | Lift hg19 → hg38 with the UCSC `hg19ToHg38` chain. Assign an hg38 ID only if both ends lift through one chain on the + strand with the span unchanged. | **Done**, see §12; refinement P1 approved and applied. |
| U2 | DE model: **limma-voom on recovered integer counts**, library size = total mapped reads. No DESeq2 on RPM. | To apply at DE stage |
| U3 | Testable set: **≥ 1 read in ≥ 10 samples of each group** (143 circRNAs in the hg19 cleaned matrix). Candidates failing it are "not measurable in this cohort". | To apply at DE stage |
| U4 | log-CPM offset: 0.5 reads (as in `GSE218203_expression_log2_RPM.csv`). | Final |
| U5 | Batch as a model covariate; **no ComBat**. | To apply at DE stage |
| U6 | RIN is a required covariate. Whether to also adjust for detection depth had **no recommendation** (it may remove real neuronal circRNA loss). Proposed default: primary model without it, a sensitivity model with it. | **Still needs your choice** at DE stage |
| U7 | Keep the 3 PCA-flagged samples and 4 Braak-4 controls; run sensitivity analyses excluding each set. | To apply at DE stage |
| U8 | Check CDR1as identity on GRCh38. | Partly done, see §12 |
| U9 | Recorded sex used as given. | Final |

## 12. hg19 → hg38 liftover (U1) [V]
Script `scripts/GSE218203/07_liftover_hg38.py` with `liftover.py` (own ~80-line chain reader, no new dependency; 8 unit tests in `scripts/GSE218203/tests/`, all pass). Chain: `data/annotation/liftover/hg19ToHg38.over.chain.gz` (UCSC, SHA-256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`).

**What a liftover is:** the two genome builds are aligned to each other in blocks without gaps. Inside a block, an hg19 position maps to hg38 by a fixed offset. A circRNA is lifted by mapping its first and last base.

| Outcome | All 13,401 | In cleaned matrix (8,381) |
|---|---|---|
| Lifted under the approved rule (hg38_ID assigned) | 13,111 | 8,186 |
| `span_changed`: both ends lift exactly, span differs between builds | 251 | 173 |
| Failed: region inverted in hg38 | 36 | } 22 |
| Failed: ends on different chains | 3 | |

**Validation (lifted set)** — independent of the chain file:
- Both ends on exon boundaries of one gene: 12,524 in hg19 RefSeq → 12,573 in hg38 RefSeq and 12,691 in hg38 Ensembl v108. **No circRNA annotated in hg19 lost its exon match in hg38.** A wrong offset would destroy these matches.
- Host gene identical in hg19 vs hg38 RefSeq for 12,489; the 35 differences I checked are gene renames (e.g. MFSD14A → SLC71A1, EFCAB2 → DRC8) or added read-through transcripts.
- No two circRNAs collapse onto the same hg38 coordinates; none changes chromosome.

**P1 — approved 2026-11-19 and applied.** The "span unchanged" rule was stricter than needed. The 251 `span_changed` circRNAs differ by an insertion/deletion *inside* the circRNA between builds (168 by 1 bp, 45 by 2–10 bp, 38 by > 10 bp), but their ends lift exactly: **249 of 251 land on hg38 exon boundaries**, 239 with the same host gene. Rule: a `span_changed` circRNA gets an `hg38_ID` when both hg38 ends are on exon boundaries of one gene (Ensembl v108 or RefSeq hg38). Column `hg38_ID_Rule` records which rule (U1 or P1) assigned each ID. The 2 that fail it (`chr1_149239867_149252120`, `chr1_149239867_149255307`, both in the cleaned matrix) keep hg38 coordinates but no `hg38_ID`.

**Final hg38 ID assignment:**

| | All 13,401 | Cleaned matrix (8,381) |
|---|---|---|
| hg38_ID by U1 (exact) | 13,111 | 8,186 |
| hg38_ID by P1 | 249 | 171 |
| **hg38_ID assigned** | **13,360** | **8,357** |
| No hg38_ID (39 failed + 2 span_changed off exons) | 41 | 24 |

No two assigned IDs share hg38 coordinates. The 24 circRNAs without an hg38 ID stay in the GSE218203 matrices and can still be analysed within this cohort; they just can't be matched to GRCh38 datasets.

**U8 — CDR1as.** `chrX_139865339_139866824` lifts to `chrX:140783174-140784659` (0-based start). In Ensembl v108 it overlaps CDR1 on the − strand and both ends sit on exon boundaries of LINC00632 on the + strand, i.e. antisense to CDR1, length 1,485 bp. That matches what is known of CDR1as/ciRS-7 (the antisense CDR1 locus). **Not yet cross-checked against circBase/circAtlas**, so the label stays "probable CDR1as".

**Output:** `data/processed/GSE218203/GSE218203_circRNA_hg38_liftover.csv` (13,401 rows: hg19 and hg38 coordinates, status, note, `hg38_ID` as `chr:start-end`, hg38 host gene from Ensembl and RefSeq). Summary: `results/quality_control/GSE218203/07_liftover/liftover_summary.json`. **Expression matrices keep their original hg19 IDs**; nothing has been matched to GSE339279 or GSE248417.
