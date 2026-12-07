# Stage 3 — Dataset inspection report (GSE339279)

Date: 2026-11-19 · Script: `scripts/01_inspect_dataset.py` · Nothing was modified, filtered or excluded.
All numbers below come from `results/quality_control/stage3_inspection/inspection_summary.json`.

## 1. Inputs and integrity

| File | Rows × columns | SHA-256 matches GEO |
|---|---|---|
| `GSE339279_totalRiboM_circrnaFPB_128samples.csv` | 5,296 circRNAs × 128 samples | yes |
| `GSE339279_series_matrix.txt` | metadata for 426 GEO samples (142 donors × 3 library types) | yes |

## 2. Technology (decides every later method)

- Human post-mortem **hippocampus**, **RNA-seq**, total RNA with rRNA depletion (Illumina, platform GPL24676).
- Pipeline described by the submitter: Trimmomatic 0.39 → STAR 2.7.10b (GRCh38) → **CIRCexplorer3/CLEAR 1.0.1** for circRNA calling.
- Values are **FPB** (back-splice fragments per billion mapped bases). This is already depth-normalized, not log-transformed (max 95.9, min 0, no negative values).
- **Raw back-splice read counts can be recovered exactly.** In all 128 samples, every value is an exact whole-number multiple of that sample's smallest nonzero value, so `count = FPB / min_nonzero`. Implied depth is 4.7–17.7 billion mapped bases per sample; implied back-splice reads per sample range 9,502–73,174 (median 22,977).
  - *Assumption:* the smallest value equals 1 read. This is near-certain, because otherwise every count in a sample would share a common factor.
  - *Consequence:* RNA-seq **count methods** (edgeR TMM / DESeq2-style, voom) are applicable. Microarray methods (RMA, background correction) are not.

## 3. Samples and groups

| Group (`ad status`) | n in matrix | Median age | Aged 90+ | Median RQN | Female |
|---|---|---|---|---|---|
| Control | 14 | 87.5 | 7 | 6.8 | 4 |
| AD | 44 | 79 | 2 | 5.15 | 10 |
| AD_VaD | 36 | 83 | 6 | 5.2 | 7 |
| AD_LBD | 29 | 79 | 1 | 5.2 | 6 |
| Other | 4 | 79 | 0 | 4.4 | 0 |
| NA (library 1221, GSM9892446) | 1 | 90+ | 1 | 7.9 | 1 |

- No duplicated sample IDs, GSM accessions or library names. All matrix columns match a "total RNA-Seq" metadata record.
- Organism (Homo sapiens) and tissue (hippocampus) are the same for all 426 records.
- 14 donors have metadata but are **absent from the circRNA matrix**: 3 Control, 2 AD, 6 AD_VaD, 3 AD_LBD. GEO does not say why; the submitter probably applied QC. Listed in `inspection_summary.json`.
- Batches: 7 plates, all with mixed diagnoses. Plate4 has no controls. Batch is not confounded with diagnosis.
- **Confounding to plan for:** controls are older (median 87.5 vs 79–83; Mann-Whitney p = 0.0099 vs all AD) and have higher RNA quality (RQN 6.8 vs ~5.2; p = 0.0095). Age and RQN must be covariates in differential expression and checked in ML.
- Age is censored at "90+" (GEO privacy rule) for 17 samples.
- The cohort is mostly male (75%).
- Pandas reads the string `NA` as missing. Every later script must use `keep_default_na=False` so that the "NA" diagnosis label is not silently lost.

## 4. Features (circRNA IDs)

- Format: `chrom:start-end:strand:transcript`, using GRCh38 coordinates. Every ID has start < end. The genomic span is 106 bp – 563 kb (median 10.1 kb).
- The host transcript ID is Ensembl for 3,649 features and RefSeq for 1,586 (1,438 NM_ + 148 NR_). CLEAR uses both annotations.
- All IDs are unique, and there are 5,235 distinct back-splice junctions. **No junction appears under two different IDs**, so mixing Ensembl and RefSeq IDs did not duplicate any circRNA.
- 61 IDs are not standard. They are still valid molecules, but they need a decision in Stage 4:
  - 46 are on **alternative haplotype contigs** (`chr1_KI270763v1_alt…`). These may duplicate primary-assembly loci.
  - 40 have a suffix such as `_2` or `_4` (`NM_001350249_2`). The suffix marks a transcript that maps to more than one locus, e.g. the chrY pseudo-autosomal region.
  - 25 IDs have both properties, which is why 46 + 40 ≠ 61.
- 11 circRNAs are on chrY and carry sex information. They should be excluded from AD-vs-control analysis, or handled with care, because the cohort is 75% male.

## 5. Missing values, zeros and detection

- **There are no missing (NaN) values.** 42.5% of entries are exactly 0.
- A 0 here means **no back-splice read was observed** (undetected or low expression). It is not an unmeasured value, so imputation is **not** appropriate; zeros will be handled by count-based filtering.
- Every circRNA is detected in ≥ 33 of 128 samples (≥ 26%). The submitter therefore already filtered out rare circRNAs. Detection rates: 811 circRNAs in ≥ 90% of samples, 2,010 in 50–90%, and 2,475 in 10–50%.
- Detected circRNAs per sample: 1,494–4,037 (median 3,118). Two AD samples are low: **1220 (1,494)** and **1211 (~1,800)**. They are flagged for investigation in Stage 4/5 and are **not excluded**.

## 6. Figures

- `fig1_group_batch_sex.png`: group sizes, plate × group, sex × group
- `fig2_age_rqn_by_group.png`: age and RQN by group
- `fig3_expression_distributions.png`: value histogram, per-sample boxplots, detected circRNAs per sample
- `fig4_feature_detection_rate.png`: per-circRNA detection rate

## 7. Decisions needed before Stage 4

1. **Label definition.** Options: (a) Control vs all AD (14 vs 109), the recommended primary analysis; (b) Control vs pure AD (14 vs 44), as a sensitivity analysis. "Other" (4) and "NA" (1) would be excluded in both, with the reason logged.
2. **Recover integer counts** and use count-based methods (filterByExpr + TMM). Recommended.
3. **Alt-contig and multi-locus IDs (61):** remove the 46 alt-contig features and keep the 15 primary-assembly `_N` features, flagged.
4. **chrY circRNAs (11):** exclude them from modelling.
5. **R is not installed.** limma/edgeR are R packages. Either install R + Bioconductor (new dependency), or use the Python ports (PyDESeq2, a new pip dependency), or do TMM/voom-style normalization manually in NumPy.
