# Cross-dataset validation report

Script: `06_cross_dataset_validation.py`, `06b_cross_dataset_figure.py`. The two expression matrices were never merged.

## Matching [V]
- Key: GRCh38 chromosome + 0-based start + end, plus strand where GSE218203 knows it. GSE339279 coordinates are native GRCh38. GSE218203 uses the verified hg19 → hg38 liftover (`hg38_ID`; 13,360 of 13,401 converted).
- **Convention check:** exact key 3,287 matches; every ±1 bp shift of either end 0 matches. Both datasets therefore use the same convention.
- 3,287 circRNAs are common; 0 strand conflicts. Only **99** of them are testable in both main DE analyses, because GSE218203 is very sparse. Host-gene names were never used to match.

## Candidate validation (`candidate_validation_results.csv`) [V]
| Candidate | Source | GSE339279 log2FC A / B | GSE218203 log2FC (P) | Category |
|---|---|---|---|---|
| **HOMER1** circRNA (chr5:79439009-79457018, −) | frozen panel | −0.70 / −0.64 | **−1.01 (0.041)** | **Significant in both** (same direction) |
| STRN, PCNX2, NDST3, DMD, APC, RASA1, SLC8A1, NCOA3 | frozen panel | all negative | — | Unable to validate (too sparse in GSE218203) |
| ZNF800 | frozen panel | −0.62 / −0.57 | — | Unable to validate (not detected in GSE218203) |
| SULF2, APLF, FAM126A | FDR < 0.10 in A only | negative in A; sign flips or weakens in B | — | Unable to validate (too sparse) |

- HOMER1 is the only frozen candidate testable in GSE218203. It is the only test, so the BH-adjusted P within the panel is also 0.041; it is also nominally lower in AD in the Braak-4 sensitivity analysis. This is **nominal, single-cohort replication of one circRNA**, not a validated biomarker.
- Annotation confidence for HOMER1: high (both ends on exon boundaries in both datasets; exact liftover).

## Genome-wide direction of effect (99 circRNAs testable in both) [V]
| GSE339279 labels | Same direction | Binomial P vs 50% | Spearman log2FC |
|---|---|---|---|
| Version A | 63 / 99 | 0.009 | −0.05 |
| Version B | 65 / 99 | 0.002 | **0.40** |

Both versions agree in direction more often than chance. Effect sizes agree only with version B labels. [V] That is independent, modest support for the corrected labels, but not proof. [I]

## Interpretation [I]
- **Different biology and technology:** bulk hippocampus (total RNA, CLEAR) vs laser-captured temporal-cortex pyramidal neurons (CIRCexplorer2). Agreement is not expected for every circRNA, and disagreement is not proof of a false finding.
- **Sparsity is the main barrier:** 9 of 10 candidates cannot be assessed in GSE218203, so "unable to validate" means not measurable, not a negative result.
- **Next step:** GSE248417 (bulk tissue, GRCh38, same coordinate convention as GSE339279) is the natural independent cohort for these candidates.
