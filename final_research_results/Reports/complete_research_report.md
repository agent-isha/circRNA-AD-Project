# Establishing the role of circRNAs as biomarkers in Alzheimer's disease — complete research report

Date: 2026-11-22. Inputs: the verified cleaned files in `final_cleaned_datasets/` (no cleaning repeated).
Detail reports: `biomarker_discovery_report.md`, `cross_dataset_validation_report.md`, `feature_selection_report.md`, `machine_learning_report.md`, `bias_and_reliability_audit.md`.

## Summary
1. **No circRNA is significantly differentially expressed (FDR < 0.05) in a label-robust way.**
   - In GSE218203 (43 AD / 40 HC neurons) nothing reaches FDR < 0.05 in the main or Braak-4 sensitivity models.
   - In GSE339279 one hit appears with the GEO labels (SULF2) and none with the proposed corrected labels.
2. **One candidate replicates nominally across datasets: a HOMER1 circRNA** (GRCh38 chr5:79439009-79457018, − strand).
   - It is lower in AD in both GSE339279 label versions (P 0.001 / 0.008).
   - It is also lower in AD in GSE218203 (log2FC −1.01, P = 0.041).
   - Its coordinates match exactly with high annotation confidence. This is a lead for further study, not a validated biomarker.
3. **The other 9 frozen candidates can't be assessed** in GSE218203 (too sparse in neurons). That is not a failed replication.
4. **Direction of change agrees across datasets more than chance:** 63–65 of 99 circRNAs testable in both. Effect sizes agree only with the corrected GSE339279 labels (ρ 0.40 vs −0.05), modest independent support for that correction.
5. **Exploratory classifier (GSE218203, nested CV):**
   - Elastic-Net logistic regression: ROC-AUC 0.72 ± 0.02 (95% CI 0.62–0.83), balanced accuracy 0.64, sensitivity 0.65, specificity 0.63.
   - Permutation p = 0.005 (smallest possible with 200 permutations). Clinical covariates alone reach AUC 0.60.
   - The signal is real but weak and diffuse, partly mixed with sequencing-depth variation, and far from clinical utility.

## Answers to the required outputs
| Item | Result | File |
|---|---|---|
| DE tables | 7 scenarios | `Biomarker_Discovery/DE_*.csv` |
| Ranked candidates | frozen panel (10) + FDR < 0.10 list (8 entries, 6 circRNAs) | `FROZEN_candidate_panel_GSE339279.csv`, `ranked_candidates_FDR_lt_0_10_any_scenario.csv` |
| Cross-dataset validation | 1 significant in both (HOMER1), 12 unable to validate, 0 inconsistent among candidates | `Cross_Dataset_Validation/candidate_validation_results.csv` |
| Selected circRNA features | Elastic-Net, 139 circRNAs (full-data fit); descriptive stable consensus of 7 | `final_model_features.csv`, `stable_consensus_panel_descriptive.csv` |
| Models compared | 18 configurations | `Machine_Learning/model_comparison.csv` |
| Best-fit model | Elastic-Net LR, C = 1.0, l1_ratio = 0.2 | `Machine_Learning/final_model/` |
| Confusion matrix (best, seed 0) | TP 31, FN 12, TN 24, FP 16 | `figures/confusion_LR_ElasticNet_all.png` |
| Accuracy / Balanced acc. | 0.639 / 0.638 | |
| Precision / Recall = Sensitivity / Specificity | 0.654 / 0.647 / 0.630 | |
| F1 / ROC-AUC / PR-AUC | 0.649 / 0.719 / 0.747 | |
| ROC & PR figures | | `figures/roc_pr_models.png`, `roc_pr_feature_selection.png` |
| Feature importance & stability | | `feature_importance_final_model.png`, `feature_selection_stability.png` |
| Calibration | | `figures/calibration.png` |
| Permutation tests | Elastic-Net p = 0.005 (smallest possible with 200 permutations); primary L2 p = 0.010 (smallest possible with 100 permutations) | `Machine_Learning/permutation_*.json` |

## Distinguishing association from prediction
- **Association:** differential expression for single circRNAs (none significant after correction, except label- or covariate-dependent hits).
- **Prediction:** the classifier detects a weak multivariate pattern. Its features are not individually significant, are unstable across folds, and should not be read as biomarkers one by one.

## Main limitations
1. **Uncertain labels:** GSE339279 version B diagnoses are inferred, not confirmed, and the dataset has only 11–14 controls.
2. **Sparse neuron data:** GSE218203 is very sparse (median 329 circRNAs detected per sample), so most candidates can't be measured there.
3. **Different datasets:** tissue, region, circRNA caller and unit all differ between the two.
4. **No external test:** the final model is untested on independent data; GSE339279 was used for discovery.
5. **Optimistic winner:** the selected model's estimate is slightly optimistic (chosen among 18 configurations). The pre-specified primary model gives AUC 0.70.

## Recommended next steps
1. Test the HOMER1 circRNA and the frozen panel in GSE248417, an independent bulk-tissue cohort with the same coordinate convention.
2. Ask the GSE339279 submitters to confirm the labels (draft prepared, not sent).
3. Rerun the classifier with depth- and detection-residualised features as a sensitivity check.
4. Treat all results as exploratory; no clinical claims.

## Reproducibility
- **Scripts:** `Scripts/` (01–11 plus helpers; 4 unit tests for the pipeline components).
- **Run order:** `01_verify_inputs.py` → `02_de_GSE339279.R` → `03_freeze_candidates.py` → `04a_*.py` → `04_de_GSE218203.R` → `05_*.py` → `06_*.py` → `06b_*.py` → `07_ml_nested_cv.py` → `08_ml_permutation_test.py` → `09_ml_evaluate.py` → `09b_*.py` → `10_final_model.py` → `11_package_results.py`.
- **Software:** R scripts use conda env `circrna-r` (R 4.4.3, limma 3.62.1, edgeR 4.4.0); Python 3.13, scikit-learn 1.7.2.
- **Seeds:** 0 for all randomness; outer CV seeds 0–4.
