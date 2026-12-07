# GSE218203 — differential expression, AD vs HC (TCPY neurons)

Date: 2026-11-19. Scripts: `scripts/GSE218203/08_prepare_de_inputs.py`, `09_limma_voom_de.R`, `10_summarize_de.py`.
Tags: **[V]** verified from the data/code output; **[I]** my interpretation.

## Bottom line
**No circRNA is differentially expressed between AD and HC at FDR < 0.05 in the primary model** (0 of 143 tested). 11 reach nominal p < 0.05, against ~7 expected by chance. This is a negative result for a genome-wide screen in this cohort, not evidence that circRNAs are unchanged: the median 95% CI for a log2 fold change is 1.6 units wide, so only large effects (roughly ≥ 1.7-fold) were detectable. [V]/[I]

## What was tested [V]
- **Samples:** 83 TCPY donors (43 AD / 40 HC), one per donor.
- **Features:** 143 circRNAs with ≥ 1 back-splice read in ≥ 10 AD and ≥ 10 HC samples (approved U3). They hold 50% of all back-splice reads in the cleaned matrix; 141 have an hg38 ID.
- **Method (U2):** limma-voom on exactly recovered integer counts; library size = total mapped reads; no TMM (one circRNA holds about half of the reads, so TMM's assumption can't be checked). Empirical Bayes moderation; BH correction within the 143.
- **Primary model:** `~ Diagnosis + Age + Sex + log2(PMI) + RIN + Batch`. Batch as covariate, no ComBat (U5); RIN required (U6). Numeric covariates z-scaled; PMI log-transformed because it is skewed (1.2–48 h).
- **U6:** you did not choose, so I applied the proposed default: detection depth **not** in the primary model, added in sensitivity model S1.

## Results [V]

| Model | Samples (AD/HC) | FDR < 0.05 | FDR < 0.10 | nominal p < 0.05 |
|---|---|---|---|---|
| P — primary | 83 (43/40) | **0** | 0 | 11 |
| S1 — + log2(detected circRNAs) (U6) | 83 (43/40) | 1 | 3 | 12 |
| S2 — without 3 PCA-flagged samples (U7) | 80 (41/39) | 0 | 0 | 11 |
| S3 — without 4 Braak-4 controls (U7) | 79 (43/36) | 0 | 0 | 10 |
| Baseline: Mann–Whitney on log-CPM, no covariates | 83 | 0 | — | 16 |

- **Models agree:** log fold changes correlate ρ = 0.97 (S1), 0.97 (S2), 0.93 (S3) with the primary. All 11 nominal hits keep their direction in every model; 8 stay at p < 0.05 in all four.
- **Global shift:** 65% of circRNAs are lower in AD in the primary model (median log2FC −0.18). Adjusting for detection depth (S1) shrinks this to 57% (median −0.08). This matches the lower detection in AD found in QC; whether it is biology (neuronal circRNA loss) or technical can't be separated here. [I]
- **Diagnostics:** p-value histograms are close to uniform, with a small excess below 0.05 (`fig_pvalue_histograms.png`). The voom mean–variance trend is well behaved; its high end is set by a single circRNA (the CDR1as candidate).

### Nominal hits in the primary model (none survives FDR)

| hg19 ID | hg38 ID | Host gene | log2FC [95% CI] | p | FDR | p in S1 / S2 / S3 | Mann–Whitney p |
|---|---|---|---|---|---|---|---|
| chr3_171965322_171969331 | chr3:172247532-172251541 | FNDC3B | +1.39 [0.49, 2.29] | 0.003 | 0.23 | 0.001 / 0.004 / 0.003 | 0.036 |
| chr17_65941524_65972074 | chr17:67945408-67975958 | BPTF | +1.40 [0.47, 2.32] | 0.003 | 0.23 | **0.0001 (FDR 0.008)** / 0.004 / 0.004 | 0.12 |
| chr1_243776972_244006584 | chr1:243613670-243843282 | AKT3 | −1.18 [−2.12, −0.25] | 0.013 | 0.40 | 0.019 / 0.043 / 0.042 | 0.003 |
| chr13_78293666_78327493 | chr13:77719531-77753358 | SLAIN1 | +1.12 [0.23, 2.00] | 0.014 | 0.40 | 0.001 / 0.023 / 0.003 | 0.028 |
| chrX_110385323_110416309 | chrX:111142095-111173081 | PAK3 | −1.17 [−2.13, −0.22] | 0.016 | 0.40 | 0.022 / 0.018 / 0.061 | 0.005 |
| chr7_91924202_91991587 | chr7:92294888-92362273 | ANKIB1 | −0.97 [−1.76, −0.18] | 0.017 | 0.40 | 0.026 / 0.020 / 0.033 | 0.017 |
| chr1_65830317_65831879 | chr1:65364634-65366196 | DNAJC6 | +0.97 [0.11, 1.83] | 0.027 | 0.54 | 0.015 / 0.036 / 0.031 | 0.094 |
| chr1_117944807_117957453 | chr1:117402185-117414831 | MAN1A2 | −0.99 [−1.92, −0.07] | 0.035 | 0.54 | 0.032 / 0.098 / 0.073 | 0.005 |
| chrX_139865339_139866824 | chrX:140783174-140784659 | LINC00632 (probable CDR1as) | +0.39 [0.02, 0.77] | 0.039 | 0.54 | 0.005 / 0.019 / 0.050 | 0.066 |
| chr5_78734832_78752841 | chr5:79439009-79457018 | HOMER1 | −1.01 [−1.98, −0.04] | 0.041 | 0.54 | 0.068 / 0.085 / 0.039 | 0.075 |
| chr7_91924202_91957214 | chr7:92294888-92327900 | ANKIB1 | +0.98 [0.00, 1.95] | 0.049 | 0.54 | 0.021 / 0.028 / 0.012 | 0.144 |

- **The one S1 FDR hit (BPTF circRNA)** appears only after adjusting for detection depth, and the covariate-free Mann–Whitney test gives p = 0.12. I treat it as model-dependent, not as a finding. [I]
- Detection fractions in AD vs HC, CIs and all models for every circRNA: `GSE218203_DE_combined.csv`.

## What this means for the project [I]
- GSE218203 was chosen as the **validation** cohort. A genome-wide screen in it does not produce biomarker candidates; the nominal hits are hypotheses only.
- When discovery candidates exist (GSE339279, once its labels are resolved), each should be looked up here by hg38 ID. A candidate outside the 143 testable circRNAs is "not measurable in this cohort", not "not replicated" (U3).
- Low power is the main limitation: ~3,100 back-splice reads per sample in neurons purified by laser capture.

## Files
`results/differential_expression/GSE218203/`:
- `GSE218203_DE_combined.csv` — 143 circRNAs, all models + baseline + detection + IDs
- `DE_P.csv`, `DE_S1.csv`, `DE_S2.csv`, `DE_S3.csv` — full limma `topTable` per model
- `design_*.csv`, `model_info.csv`, `sessionInfo.txt` (R 4.4.3, limma 3.62.1, edgeR 4.4.0)
- `de_summary.json`
- figures: `fig_volcano_primary.png`, `fig_pvalue_histograms.png`, `fig_logFC_primary_vs_S1.png`, `voom_mean_variance_{P,S1,S2,S3}.png`

Inputs: `data/intermediate/GSE218203/de_inputs/` (testable counts, sample covariates, feature table).
Tests: `scripts/GSE218203/tests/` (10 pass: liftover, testable-set filter, BH adjustment).

## Open
- **U6** was applied as the proposed default; confirm, or choose the detection-adjusted model as primary.
- No candidate selection, cross-dataset matching, meta-analysis or ML has been done.
