# Feature selection report (GSE218203, nested cross-validation)

Scripts: `07_ml_nested_cv.py`, `09_ml_evaluate.py`, `09b_stable_consensus_panel.py`, `ml_components.py`.

## Leakage control [V]
Every label-dependent step was fitted inside the training part of each outer fold, with its settings tuned by an inner 4-fold CV: L1 strength, k for mutual information, RFE size, random-forest selection size, stability threshold. The only pre-filter is label-free: keep circRNAs detected in ≥ 20% of the *training* samples, about 247 of 8,381; "detected" = above that sample's zero-read floor. The GSE339279 panel was frozen before GSE218203 labels were used. Classifier for the comparison: L2 logistic regression with C tuned inside the folds. Outer CV: 5 folds × 5 seeds, identical for every method.

## Comparison [V]
| Feature set | ROC-AUC mean ± SD (seeds) | 95% CI (seed 0) | Balanced acc. | Median # features | Stability (Jaccard) | AUC − covariate model, 95% CI |
|---|---|---|---|---:|---:|---|
| All detected circRNAs + L2 (primary) | 0.699 ± 0.032 | 0.58–0.80 | 0.636 | 247 | 0.83* | −0.02 to 0.26 |
| All + Elastic-Net (embedded) | **0.719 ± 0.023** | 0.62–0.83 | 0.638 | 123 | 0.39 | **0.003 to 0.30** |
| RFE → L2 | 0.691 ± 0.062 | 0.64–0.85 | 0.653 | 50 | 0.29 | 0.06 to 0.31 |
| L1 selection → L2 | 0.686 ± 0.059 | 0.65–0.86 | 0.633 | 37 | 0.28 | 0.05 to 0.33 |
| L1 logistic (embedded) | 0.670 ± 0.050 | 0.63–0.84 | 0.629 | 39 | 0.28 | −0.01 to 0.32 |
| Random-forest importance → L2 | 0.664 ± 0.044 | 0.58–0.81 | 0.615 | 50 | 0.29 | −0.02 to 0.27 |
| Mutual information → L2 | 0.630 ± 0.021 | 0.48–0.73 | 0.581 | 50 | 0.19 | −0.11 to 0.18 |
| **GSE339279 frozen panel** (9 present) → L2 | 0.629 ± 0.034 | 0.47–0.71 | 0.574 | 9 | 1.00 | −0.15 to 0.19 |
| Stability (consensus) selection → L2 | 0.561 ± 0.033 | 0.44–0.68 | 0.531 | 3 | 0.16 | −0.19 to 0.15 |

*Stability of 0.83 for the "all" sets reflects only the label-free detection filter.

## What this shows [V]/[I]
- **No selection method beats using all detected circRNAs with regularisation.** Sparse panels (37–50 features) reach similar AUCs, but they are **unstable**: on average two outer folds share only ~28% of their selected circRNAs. [V]
- **Stability selection inside the folds keeps only ~3 circRNAs and performs near chance (0.56).** No small circRNA set is reliably predictive in 66 training samples. [V]
- **The biologically derived GSE339279 panel doesn't predict better than clinical covariates.** 8 of its 9 circRNAs are mostly zero in neurons. [V]
- Mutual information is the weakest data-driven method here (sparse, zero-inflated features). [I]

## Final panel choice
- **Chosen approach: Elastic-Net on all detected circRNAs.** It was selected by the pre-stated rule: highest mean AUC within the tie group, simplest model class, and fewer features than the tied L2 model. The full-data fit uses **139 circRNAs** (`Machine_Learning/final_model/final_model_features.csv`).
- No fixed "top 10/20" panel is proposed, because no small panel was stable.
- **Descriptive stable consensus** (`stable_consensus_panel_descriptive.csv`): circRNAs selected in ≥ 80% of fits by ≥ 2 sparse selectors. It has 7 members:
  - FNDC3B, SLAIN1, DNAJC6 (higher in AD in GSE218203, P 0.003–0.03, but not higher in AD in GSE339279: inconsistent)
  - MAN1A2 (lower in AD; not in GSE339279)
  - APLF (lower in AD in GSE339279 version A, P < 0.001; too sparse for GSE218203 DE but chosen in 96–100% of fits)
  - MNAT1, DGKB (depth-correlated; see the bias audit)
- This list was built from all folds, so its predictive value must not be read from the same data.

Files: `feature_selection_comparison.csv`, `feature_selection_frequency.csv`, `stable_consensus_panel_descriptive.csv`, `figures/feature_selection_stability.png`.
