# Biomarker discovery report — differential expression

Scripts: `02_de_GSE339279.R`, `03_freeze_candidates.py`, `04a_covariate_diagnostics_GSE218203.py`, `04_de_GSE218203.R`, `05_de_tables_and_figures.py`.
**[V]** = computed from the data; **[I]** = interpretation.

## Inputs (verified, `input_summary_table.csv`) [V]
| Dataset | Samples | AD | Control | circRNAs |
|---|---:|---:|---:|---:|
| GSE218203 (TCPY neurons) | 83 | 43 | 40 | 8,381 |
| GSE339279 version A (GEO labels) | 123 | 109 | 14 | 5,233 |
| GSE339279 version B (proposed corrected; provisional) | 112 | 101 | 11 | 5,233 |

## Method
- **limma with voom precision weights** on the log2 scale of each cleaned matrix. voom needs the counts behind the log2 values; both datasets' values are exact multiples of one read, so integer counts are established, and the library size is the unit's own denominator (mapped bases for FPB, total mapped reads for RPM). FPB/RPM were never used as counts; DESeq2 was not used.
- **GSE339279** (A and B separately): `~ Diagnosis + Age + Sex + RQN` (kept small: 11–14 controls); sensitivity `+ Batch`. edgeR `filterByExpr` → 1,015 (A) / 1,058 (B) circRNAs tested.
- **GSE218203**: `~ Diagnosis + Age + Sex + log2 PMI + RIN + Batch` (all VIF ≤ 1.4). Tested: the 143 circRNAs with ≥ 1 read in ≥ 10 AD and ≥ 10 HC (approved rule). Sensitivity: without the 4 Braak-4 controls; + detection depth.
- **Braak stage was not used**: it separates AD (all 5–6) from HC (0–4) completely; adjusting for it would remove the disease effect. RIN is lower in AD (7.1 vs 7.8, p = 0.009), and AD detects fewer circRNAs (296 vs 370, p = 0.03).
- BH correction within each analysis.

## Results [V]
| Scenario | Tested | FDR < 0.05 | FDR < 0.10 | P < 0.05 | Expected P < 0.05 by chance |
|---|---:|---:|---:|---:|---:|
| GSE218203 main (43/40) | 143 | **0** | 0 | 11 | 7.2 |
| GSE218203 without Braak-4 HC (43/36) | 143 | 0 | 0 | 10 | 7.2 |
| GSE218203 + detection depth | 143 | 1 (BPTF) | 3 | 12 | 7.2 |
| GSE339279 A primary (109/14) | 1,015 | 1 (SULF2) | 3 | 138 | 50.8 |
| GSE339279 A + batch | 1,015 | 2 | 2 | 130 | 50.8 |
| GSE339279 B primary (101/11) | 1,058 | **0** | 0 | 47 | 52.9 |
| GSE339279 B + batch | 1,058 | 0 | 0 | 48 | 52.9 |

- **Label sensitivity (GSE339279):** version A shows an excess of small P-values; version B does not. log2FC between A and B correlate only weakly (Spearman 0.06, 1,009 circRNAs). The three FDR < 0.10 hits in A (SULF2, FAM126A, APLF) all lose significance in B, and SULF2 and FAM126A even change sign. **No GSE339279 finding is robust to the label question.** [V]
- **GSE218203:** no circRNA is significant in the main model or the Braak-4 sensitivity analysis. The detection-adjusted hit (BPTF) depends on that covariate. [V]

## Frozen candidate panel (hypothesis list) [V]
Rule fixed before any GSE218203 label was used in this pipeline: nominal P < 0.05 in **both** GSE339279 primary models with the same direction. 10 circRNAs, all **lower in AD**: HOMER1, STRN, PCNX2, NDST3, DMD, APC, RASA1, SLC8A1, ZNF800, NCOA3 (`FROZEN_candidate_panel_GSE339279.csv`, SHA-256 in `frozen_panel_record.json`). None reaches FDR < 0.05 in version B. Disclosure: GSE218203 DE results from an earlier session (all non-significant) existed; the rule uses GSE339279 statistics only.

## Files
`DE_<dataset>_<scenario>.csv` (Feature ID, host gene, coordinates, strand, genome, log2FC with 95% CI, P, BH-adjusted P, direction, sample counts, scenario), `DE_all_scenarios_combined.csv`, `DE_summary_by_scenario.csv`, `ranked_candidates_FDR_lt_0_10_any_scenario.csv`, `GSE339279_label_sensitivity.csv`, covariate diagnostics, `figures/` (7 volcano plots, 3 heatmaps, 3 distribution plots).

## Interpretation [I]
No circRNA is a validated AD biomarker from these analyses. Significance in one label version or one model is not evidence of a biomarker.
