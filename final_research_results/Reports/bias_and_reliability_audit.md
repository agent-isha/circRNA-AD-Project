# Bias and reliability audit

## 1. Leakage controls (all verified in code) [V]
| Risk | Control |
|---|---|
| Feature selection on all data | Every label-dependent selector sits inside a Pipeline fitted on outer-training folds; settings tuned in inner CV |
| Scaling on all samples | StandardScaler inside the Pipeline |
| Hyperparameters tuned on test samples | Inner 4-fold CV only; outer folds used only for prediction |
| Threshold tuned on test labels | Fixed at 0.5 before analysis |
| Training predictions reported | All metrics from outer out-of-fold predictions |
| Repeated donors | One sample per donor (verified), so stratified splits are valid |
| Candidate list chosen with test labels | GSE339279 panel frozen before GSE218203 labels were used (SHA-256 recorded). GSE218203 DE results from an earlier session existed; disclosed. |
| Unfair model comparison | Identical outer splits (5 folds × 5 seeds) for all 18 configurations |
| Model-selection optimism | Winner chosen from 18 configurations on the same folds, so its estimate is optimistic. A primary model was named in advance; the full nested procedure was permutation-tested for both. |

## 2. Is the signal biological or technical / clinical? [V]
**Baselines (ROC-AUC, mean of 5 seeds):** clinical covariates only (age, sex, log2 PMI, RIN) 0.597; technical only (detected circRNAs, mapped reads) 0.570; majority class 0.500. circRNA models: 0.66–0.72.

**Adding circRNAs to covariates:** circRNA + covariates scores 0.694, no better than circRNA alone (0.699 for the same L2 model). The covariates add nothing beyond the circRNAs.

**Selected model vs covariate baseline:** the paired-bootstrap 95% CI of the AUC difference is 0.003 to 0.30, positive but only just.

**Permutation test of the full nested procedure:**
- Elastic-Net: observed 0.726, p = 0.005 (smallest possible with 200 permutations)
- Primary L2: observed 0.691, p = 0.010 (smallest possible with 100 permutations)

**Covariate differences by group (GSE218203):**
- RIN is lower in AD (7.1 vs 7.8, p = 0.009).
- Detected circRNAs are lower in AD (296 vs 370, p = 0.03).
- Age (p = 0.52), PMI (p = 0.42), sex (p = 0.37), batch (p = 0.83) and mapped reads (p = 0.26) don't differ.
- Braak stage separates the groups completely, so it was excluded as a predictor and covariate.

**Proxy check of the final model's 25 most influential circRNAs** (Spearman, all 83 samples):

| Covariate | Features with p < 0.05 | Median abs. rho |
|---|---|---|
| Age | 0 / 25 | 0.08 |
| PMI | 0 / 25 | 0.09 |
| RIN | 1 / 25 | 0.09 |
| Batch (Mann-Whitney) | 2 / 25 | — |
| Detected circRNAs | 9 / 25 | 0.13 |
| **Total mapped reads** | **17 / 25** | 0.29 |

**Does the out-of-fold score track covariates within a diagnosis group?**
- **Within AD:** the score correlates with PMI (ρ = 0.39, p = 0.01) and with detected circRNAs (ρ = −0.33, p = 0.03). RIN is borderline (ρ = −0.29, p = 0.06).
- **Within HC:** no covariate correlates with the score (all p > 0.16).
- **Batch:** no association within either group.

## 3. Conclusions [I]
1. **Not RIN, age or batch:** the classifier is not simply reading RIN, age or batch. Its features barely correlate with them, and the covariate-only model is clearly weaker.
2. **Some technical content:** many influential circRNAs co-vary with sequencing depth, even after RPM normalisation. Within AD, the score also partly follows PMI and detection depth. Mapped reads don't differ by diagnosis, so depth can't create the AD signal alone. Still, some model weight is spent on technical variation, and performance could be partly helped by the lower detection in AD. A depth- and detection-residualised sensitivity model is the recommended next check.
3. **Unstable panels:** stability is low for sparse panels (Jaccard ~0.28). The data support a diffuse, weak multivariate signal, not a small reproducible biomarker panel.
4. **Small, noisy, single-cohort:** n = 83 gives wide CIs (AUC 95% CI ~0.62–0.83). There is no independent test cohort with the same technology.
5. **GSE339279 labels are provisional:** version B diagnoses are inferred, not confirmed. Raw-read sex checks do not establish diagnosis.

## 4. Limitations
- **Tissues and pipelines differ:** bulk hippocampus vs laser-captured neurons, with different callers and units. Cross-dataset agreement is limited mainly by sparsity.
- **GSE339279 is small on the control side:** only 11–14 controls, and controls are older with higher RNA quality in both label versions.
- **No external validation:** the full-data model has never been tested on independent data.
- **Not for clinical use:** none of these results supports clinical diagnostic use.
