# Machine-learning report — AD vs HC classification in GSE218203

Scripts: `07_ml_nested_cv.py`, `08_ml_permutation_test.py`, `09_ml_evaluate.py`, `10_final_model.py`.
**This is an exploratory research classifier, not a diagnostic test.**

## Design [V]
- **Data:** 83 TCPY donors (43 AD = 1, 40 HC = 0), one sample per donor, so plain stratified splits are correct. Samples are rows and circRNAs columns (transposed and matched by sample ID).
- **Nested CV:** outer 5-fold stratified × 5 seeds, the same splits for all 18 configurations. Inner 4-fold for tuning and selection, scored by ROC-AUC.
- **Pipeline:** all fitted on training folds only: detection filter → scaling → selection → classifier.
- **Threshold:** fixed at 0.5 (decision value 0 for SVMs); none was tuned.
- **Primary model, named in advance:** L2 logistic regression on all detected circRNAs.
- **Inputs:** A = circRNA only. B = clinical covariates only (Age, Sex, log2 PMI, RIN). C = circRNA + covariates. Batch and Braak stage were never predictors.
- **Software:** scikit-learn 1.7.2. XGBoost is not installed, so scikit-learn's GradientBoostingClassifier was used instead of adding a dependency.

## Results (outer-fold predictions only) [V]
Mean over 5 seeds (SD for AUC); 95% CI from a stratified bootstrap of the seed-0 predictions.

| Model | ROC-AUC | 95% CI | Bal. acc. | Accuracy | Precision | Recall = Sens. | Specificity | F1 | PR-AUC |
|---|---|---|---|---|---|---|---|---|---|
| **Elastic-Net LR (selected)** | **0.719 ± 0.023** | 0.62–0.83 | 0.638 | 0.639 | 0.654 | 0.647 | 0.630 | 0.649 | 0.747 |
| Gradient boosting | 0.714 ± 0.034 | 0.64–0.85 | 0.650 | 0.653 | 0.648 | 0.721 | 0.580 | 0.681 | 0.710 |
| Random forest | 0.699 ± 0.022 | 0.60–0.83 | 0.631 | 0.631 | 0.642 | 0.651 | 0.610 | 0.646 | 0.706 |
| L2 LR (primary) | 0.699 ± 0.032 | 0.58–0.80 | 0.636 | 0.639 | 0.639 | 0.702 | 0.570 | 0.667 | 0.714 |
| circRNA + covariates LR | 0.694 ± 0.025 | 0.55–0.78 | 0.621 | 0.624 | 0.621 | 0.702 | 0.540 | 0.658 | 0.704 |
| L1 LR | 0.670 ± 0.050 | 0.63–0.84 | 0.629 | 0.629 | 0.643 | 0.637 | 0.620 | 0.639 | 0.691 |
| SVM RBF | 0.669 ± 0.032 | 0.58–0.80 | 0.600 | 0.605 | 0.604 | 0.730 | 0.470 | 0.655 | 0.699 |
| SVM linear | 0.655 ± 0.014 | 0.51–0.75 | 0.592 | 0.600 | 0.583 | 0.805 | 0.380 | 0.674 | 0.696 |
| Clinical covariates only | 0.597 ± 0.046 | 0.45–0.70 | 0.572 | 0.578 | 0.576 | 0.758 | 0.385 | 0.651 | 0.604 |
| Technical only (detection, depth) | 0.570 ± 0.038 | 0.48–0.73 | 0.553 | 0.561 | 0.557 | 0.791 | 0.315 | 0.652 | 0.576 |
| Dummy (majority) | 0.500 | — | 0.500 | 0.518 | 0.518 | 1.000 | 0.000 | 0.683 | 0.518 |

Feature-selection variants are in `feature_selection_report.md`; every configuration is in `model_comparison.csv`.

**Confusion matrix, selected model** (seed 0, threshold 0.5): TP 31, FN 12, TN 24, FP 16, i.e. sensitivity 72.1%, specificity 60.0% (across the 5 seeds: 64.7% and 63.0%). Figures: `confusion_*.png` (counts and row %) for all 18 models.

**Permutation test of the full nested procedure** (labels shuffled, selection and tuning rerun every time; seed 0):

| Model | Observed AUC | Null mean (95th percentile) | Permutations | p |
|---|---|---|---|---|
| Elastic-Net (selected) | 0.726 | 0.492 (0.615) | 200 | **0.005 (smallest possible with 200 permutations)** |
| L2 LR (primary) | 0.691 | 0.495 (0.644) | 100 | **0.010 (smallest possible with 100 permutations)** |

## Model selection [V]
- **Pre-stated rule:** take the highest mean AUC; models within 0.02 of it count as tied; among tied models prefer the simplest, then the fewest features, then the most stable.
- **Tied models:** Elastic-Net (0.719), gradient boosting (0.714), random forest (0.699), L2 LR (0.699).
- **Selected: Elastic-Net logistic regression.** It is linear and interpretable, needs fewer features than L2 (median 123 vs 247), and has the smallest seed-to-seed SD among the tied linear models.
- **Its only margin over the clinical baseline** is a paired-bootstrap AUC difference of 0.003 to 0.30, i.e. barely above zero.

**Final full-data model:** Elastic-Net, tuned on all 83 donors by 4-fold CV: C = 1.0, l1_ratio = 0.2, 139 non-zero circRNAs. Saved as `Machine_Learning/final_model/final_model.joblib`, with metadata, features, versions and seeds alongside. **This fitted model has not been tested on independent data**; its expected performance is the nested-CV estimate above. GSE339279 is not a valid external test set, because it was used for candidate discovery and uses a different unit, tissue and caller.

## Honest reading [I]
- **Moderate signal:** circRNA expression in TCPY neurons separates AD from HC better than chance and somewhat better than clinical covariates. AUC is about 0.70; balanced accuracy is about 0.64.
- **Optimistic estimate:** the selected model's estimate is slightly optimistic, because it was chosen from 18 configurations evaluated on the same outer folds. The primary model, fixed in advance, avoids this bias and gives AUC 0.70.
- **Clinically weak:** specificity of about 0.6 means roughly 4 in 10 controls are called AD. This is far from any clinical use.
- **Caveats:** see `bias_and_reliability_audit.md` for the depth and PMI proxy concerns.
