# Stage 4 — Data cleaning and QC (interim report, PAUSED)

Date: 2026-11-19. Scripts: `scripts/02_clean_qc.py`, `scripts/02b_sex_concordance.py`, `scripts/02c_label_alignment_check.py`.
Stage 4 is paused before low-expression filtering because a sample-label problem was found (section 5).

## 1. Count recovery
- Integer back-splice read counts were recovered as `FPB / smallest nonzero FPB of the sample`. Maximum reconstruction error: 3.5 × 10⁻¹⁰.
- Back-splice reads per sample range from 9,502 to 73,174. The counts are sparse: the median nonzero count is 3, and 21% of nonzero values are a single read.
- Output: `data/intermediate/01_bsj_counts_recovered_5296x128.csv`, `data/intermediate/01_sample_depth_128.csv`.

## 2. Sample-level QC (as approved)
- No duplicated sample IDs or donors.
- All samples are human hippocampus, and no metadata fields are empty.
- Labels are consistent across a donor's 3 libraries.
- Excluded: "Other" (4) and "NA" (1). This leaves 123 samples: 109 AD and 14 Control by GEO labels.
- The 14 donors with metadata but no matrix column are listed as removed by the submitter (reason unknown).
- Reports: `results/quality_control/stage4_cleaning/excluded_samples_report.csv`, `data/metadata/sample_metadata_clean_123.csv`.

## 3. Feature-level QC and annotation (as approved)
- Excluded features (63): 46 on alternative-haplotype contigs and 17 on chrY. Report: `excluded_features_report_qc.csv`. 5,233 features remain.
- 13 multi-locus `_N` IDs are kept and flagged.
- Annotation against Ensembl v108 (the submitter's version; file checksum verified against Ensembl) and UCSC ncbiRefSeq:
  - Matches: 3,182 exact Ensembl, 413 Ensembl with a different transcript version, 1,622 RefSeq, 79 not found (57 of these are among the kept features).
  - Of the kept circRNAs, 5,158 have **both** back-splice ends exactly on annotated exon boundaries. That is strong evidence the coordinates are correct and use the expected 0-based-start convention.
  - Only 2 kept circRNAs have a strand that differs from the host gene, and only 4 fall outside their host transcript.
- There are 3,475 distinct host genes. One gene hosts up to 100 circRNAs; these were kept, as instructed.
- Output: `data/annotation/circRNA_annotation_5296.csv`.

## 4. Missing values and zeros
- There are no NaNs, so imputation is not used.
- Zeros track sequencing depth: the per-sample zero fraction against total back-splice reads gives Spearman ρ = −0.87. Per circRNA, the zero fraction against abundance gives ρ = −0.88.
- Zeros are **not** related to RQN (ρ = 0.10, p = 0.26) or to diagnosis (median 0.385 vs 0.409, p = 0.24).
- Conclusion: zeros mean undetected due to low abundance and finite depth. They are not missing at random and not missing by group. They are handled by count-based filtering, not imputation.

## 5. CRITICAL: GEO metadata rows are misaligned with the expression columns

**Evidence 1 — sex.** Sex was inferred independently from 4 data files: total-RNA linear TPM, poly(A)+ linear TPM, total-RNA circRNA, and poly(A)− circRNA.
- The 4 data files agree with each other on 127–142 of 142 samples.
- All 4 disagree with the recorded sex for 34 donors (17 F→M, 17 M→F; the totals are preserved, as they would be if labels were shuffled).

**Evidence 2 — offset model.** Sort the libraries by ID, and assume metadata row *i* describes data column *i + offset*:

| Segment | Libraries | Sex agreement at offset 0 / best | RQN predicted from expression, CV r at offset 0 / best |
|---|---|---|---|
| 1 | 1000 – ~1038 | 31/31 at 0 | 0.74 at 0 |
| 2 | ~1039 – 1081 | 30/38 → **37/38 at +1** | 0.11 → **0.75 at +1** |
| 3 | 1082 – end | 47/73 → **71/71 at +2** | 0.29 → **0.81 at +2** |

Two independent variables (one binary, one continuous) point to the same two break points. The two-break model explains **140/140** assignable samples with **0** sex mismatches; as published, there are 34.

**Effect on the circRNA matrix (128 samples):**
- 82 diagnosis labels change under the proposed correction.
- 24 unambiguous samples flip between Control and AD.
- As published: 109 AD / 14 Control. Proposed: 101 AD / 11 Control, with 12 samples near the break points left unassigned.

**What this does and does not show:**
- The expression files are consistent with one another. The GEO characteristics (diagnosis, sex, age, RQN, batch) for roughly libraries 1039 onward appear to be attached to the wrong libraries.
- The exact break positions are uncertain by up to 2 libraries near 1037–1039, so neighbouring samples are marked ambiguous.
- The correction is an **inference**, not a confirmation from the submitters.

Files: `sex_concordance_all_sources.csv`, `fig_sex_concordance_4_sources.png`, `fig_label_alignment_sex.png`, `label_alignment_summary.json`, `PROPOSED_corrected_label_mapping.csv` (not applied anywhere).

## 5b. Third independent source: raw reads, and corrected labels (2026-11-19)

**Raw reads [V].** For all 142 total RNA-Seq runs (ENA, PRJNA1498080), the first ~400k read-1 sequences were streamed (no reads saved) and screened for XIST-specific and chrY-specific 31-mers (repeat-masked Ensembl GRCh38 sequence; k-mers shared with chrX homologs removed). Script `scripts/02d_raw_read_sex_check.py`; comparison `scripts/02e_compare_read_sex.py`.
- Calls are unambiguous: median 104 marker reads per run; chrY fraction ≤ 0.06 in all 35 females and ≥ 0.98 in all 107 males.
- Raw reads vs processed total linear and poly(A)+ linear files: **142/142 agree**; vs total circRNA 128/128; vs poly(A)− circRNA 127/128 (one weak circRNA-based call).
- Raw reads vs GEO/BioSample sex: 108/142. **In all 34 discordant libraries the reads side with the processed files, 0 with GEO.**
- BioSample attributes are identical to the GEO characteristics (they were generated from them), so they are not independent evidence.

**Conclusion [V]/[I].** Each data column is the library its name says (column ↔ run ↔ GSM consistent). The characteristics are attached to the wrong GSMs. The proposed two-break mapping agrees with the raw reads for 141/142 libraries; the exception (1082) was already flagged as a break-point library.

**Does diagnosis move with sex and RQN? [I], not verifiable.** Batch and age were tested the same way (`scripts/02f_batch_age_alignment_check.py`): expression does not predict batch better than the majority baseline in any segment, and age predictions are noisy. They neither confirm nor refute the shift. Correcting diagnosis therefore rests on the assumption that whole rows moved, which is supported by two unrelated fields (sex, RQN) moving identically at the same break points.

**Corrected labels (new files; originals untouched).** `scripts/02g_write_corrected_labels.py`:
- `data/metadata/GSE339279_labels_corrected_142_total_RNA.csv` — per library: GEO fields, corrected fields, source GSM, label status, sex from raw reads.
- `data/metadata/sample_metadata_corrected_circ128.csv` — the 128 circRNA-matrix samples with `analysis_group`.
- Status: 26 unchanged, 31 corrected (+1), 69 corrected (+2), 16 unassigned (libraries 1033–1044 and 1079–1085 with the ±3 margin).
- circRNA matrix (128): GEO 109 AD / 14 Control → **corrected 101 AD / 11 Control**, 12 unassigned, 4 excluded ("Other"); 24 AD↔Control flips among assigned samples.
- Corrected sex matches the raw reads for 126/126 assigned libraries.

**Remaining limits.** Only 11 controls remain, so any AD vs control comparison in GSE339279 has very low power. Submitter confirmation is still the only way to verify diagnosis labels; a draft note is in `reports/GSE339279_submitter_query_draft.md` (not sent).

## 6. Not yet done
- Low-expression filtering (edgeR `filterByExpr`; R 4.4.3 / edgeR 4.4.0 / limma 3.62.1 are installed in conda env `circrna-r`).
- Final Stage 4 matrices. These depend on which labels are used.
