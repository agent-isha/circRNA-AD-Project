# circRNAs as Biomarkers in Alzheimer's Disease

Can circular RNAs (circRNAs) in brain tissue tell Alzheimer's disease (AD) apart from healthy ageing? This project answers that question with public RNA-seq data, careful data cleaning, statistical testing, machine learning, and a web app that runs the final model.

**Main result:** an Elastic-Net model built on 139 circRNAs separates AD from healthy donors with **ROC-AUC 0.72** in leakage-free nested cross-validation (permutation test P = 0.005), compared with 0.60 for clinical data alone. A **HOMER1 circRNA** is lower in AD in two independent datasets.

> Research project only. Nothing here is a clinical diagnostic tool.

---

## Contents

- [Data](#data)
- [Pipeline](#pipeline)
- [Results](#results)
- [Web app: circRNA-AD Predictor](#web-app-circrna-ad-predictor)
- [Repository layout](#repository-layout)
- [How to reproduce](#how-to-reproduce)
- [Team](#team)
- [References](#references)

---

## Data

Both datasets are public on [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/).

| Dataset | Brain tissue | Unit | Donors used | Role |
|---|---|---|---|---|
| [GSE218203](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218203) | Laser-captured pyramidal neurons, temporal cortex | RPM | 83 (43 AD, 40 healthy) | Main dataset for the model |
| [GSE339279](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339279) | Hippocampus, whole tissue | FPB | 123 of 128 (original labels) | Second dataset, to confirm findings |

- Only temporal-cortex neurons (TCPY) in GSE218203 include AD patients, so the other 4 cell types were set aside.
- Sample IDs and labels were cross-checked across three sources (0 mismatches).
- In GSE339279, each sample's sex was checked from its raw reads. Some GEO labels turned out to be attached to the wrong samples, so both the original and a corrected label set were analysed.
- Original files are kept read-only and checksummed (SHA-256). Every cleaning step is written to a log.

## Pipeline

1. **Collect** GEO matrices, series metadata and supplementary tables.
2. **Verify** every sample ID, donor and label.
3. **Clean**: keep the 83 TCPY donors; remove 5,020 circRNAs with zero reads in every donor (13,401 → 8,381). No missing values, nothing imputed.
4. **Normalize**: recover exact read counts from RPM, then use `log2((count + 0.5) / (total mapped reads + 1) × 10⁶)`.
5. **Compare groups** with limma-voom, adjusting for age, sex, post-mortem interval, RNA quality (RIN) and batch.
6. **Confirm in a second dataset**: convert coordinates hg19 → hg38 and match circRNAs exactly (3,287 shared).
7. **Machine learning** with nested cross-validation: 5 outer folds × 5 seeds = 25 test splits, with tuning in an inner 4-fold loop. Filtering, scaling and feature selection are fitted inside each training split only, so no information leaks into testing. 18 model configurations were compared.
8. **Final model**: refit on all 83 donors and save it; the web app uses this exact file.

## Results

### Model performance (nested cross-validation, mean of 5 seeds)

| Model | ROC-AUC | Balanced accuracy | Sensitivity | Specificity |
|---|---|---|---|---|
| **Elastic-Net logistic regression (selected)** | **0.719** | 0.638 | 0.647 | 0.630 |
| Gradient boosting | 0.714 | 0.650 | 0.721 | 0.580 |
| L2 logistic regression | 0.699 | 0.636 | 0.702 | 0.570 |
| Published AD circRNAs only (9 of 92 detectable) | 0.683 | 0.639 | 0.684 | 0.595 |
| Clinical data only (age, sex, PMI, RIN) | 0.597 | 0.572 | 0.758 | 0.385 |
| Majority class (chance) | 0.500 | 0.500 | 1.000 | 0.000 |

- ROC-AUC 95% CI: 0.618–0.834. PR-AUC 0.747.
- Permutation test: labels shuffled 200 times with the whole procedure rerun; P = 0.005.
- Final model: C = 1.0, l1_ratio = 0.2; 139 circRNAs with a non-zero weight.

### Key circRNAs

| circRNA (host gene) | In AD | Evidence |
|---|---|---|
| **HOMER1** (chr5:79439009-79457018, hg38) | Lower | Lower in AD in both datasets (neurons P = 0.041, hippocampus P = 0.001) |
| **CDR1as / ciRS-7** | Higher | Exact match to a well-studied published circRNA; detected in all 83 donors; P = 0.039 |
| **FNDC3B** | Higher | Largest group difference (log2FC +1.39, P = 0.003) and largest model weight (+0.645) |
| **BPTF** | Higher | P = 0.003; significant after multiple-testing correction when detection depth is included (FDR 0.008) |
| **APLF** | Lower | Lower in AD in the hippocampus; third-largest model weight (−0.533) |

Also consistent between group comparison and the model: SLAIN1, DNAJC6 (higher in AD); MAN1A2, AKT3, PAK3, MNAT1, DGKB (lower in AD).

**Scope:** these are associations from post-mortem brain tissue of 83 donors. The model has not yet been tested on an independent cohort. Next steps are a new neuron dataset, more donors, and lab validation of HOMER1 and FNDC3B.

Full reports are in [`final_research_results/Reports/`](final_research_results/Reports/).

## Web app: circRNA-AD Predictor

A FastAPI + React app that applies the saved model to new neuron samples.

- **Input:** manual form or CSV upload (cell type, unit, total mapped reads, 139 circRNAs).
- **Output:** AD-class probability, class at the fixed 0.5 threshold, the 15 circRNAs that contributed most, and a PDF report.
- **Validation:** wrong units, other cell types, missing values or samples unlike the training data are refused with a clear reason.
- **Checks:** the model passes 10 artifact checks at startup; 94 backend tests and 17 frontend tests pass; a pipeline verifier confirms the app gives the same predictions as the research model on all 83 donors.
- **Pages:** Predictor, System Diagnostics & Test Monitor, ML Pipeline Status.

Quick start (macOS/Linux, Python 3.11+ and Node.js 20+), first time only:

```bash
cd webapp/backend && python3 -m venv .venv && .venv/bin/pip install -r requirements-dev.txt
cd ../frontend && npm install
```

Then, from `webapp/`, in two terminals:

```bash
./start_backend.sh     # API on http://127.0.0.1:8002
./start_frontend.sh    # app on http://localhost:5173
```

Run the tests and checks:

```bash
./run_tests.sh         # backend (pytest) + frontend (Vitest)
./verify_model.sh      # model artifacts + inference smoke test
./verify_pipeline.sh   # full research-to-app verification
```

See [`webapp/README.md`](webapp/README.md) for the API, validation rules, deployment and a demo walkthrough.

## Repository layout

```
circRNA_AD_Project/
├── data/                      raw GEO downloads, annotation, intermediate and processed files
├── final_cleaned_datasets/    cleaned, verified datasets + MANIFEST.csv (checksums) + cleaning reports
├── final_research_results/    differential expression, cross-dataset validation, feature selection,
│                              machine learning, literature panel, reports, final model
├── scripts/                   numbered pipeline scripts (cleaning, research, final) + tests
├── reports/                   stage reports, processing log, presentation slides
├── results/                   working outputs
└── webapp/                    circRNA-AD Predictor (FastAPI backend, React frontend, tests)
```

Large public reference files (Ensembl and UCSC annotation) are not stored in the repository. Download them into `data/annotation/` if you rerun annotation or liftover:

- [Homo_sapiens.GRCh38.108.gtf.gz](https://ftp.ensembl.org/pub/release-108/gtf/homo_sapiens/Homo_sapiens.GRCh38.108.gtf.gz) (Ensembl release 108)
- [ncbiRefSeq.txt.gz, hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz) → `data/annotation/ncbiRefSeq.txt.gz`
- [ncbiRefSeq.txt.gz, hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeq.txt.gz) → `data/annotation/hg19/ncbiRefSeq.txt.gz`

## How to reproduce

**Requirements**

- Python 3.11+ with pandas, NumPy, SciPy, scikit-learn 1.7.2 (the version the model was saved with), joblib, matplotlib, seaborn and pytest.
- R with Bioconductor packages limma and edgeR (for differential expression).

**Order**

1. Data cleaning: run `scripts/final/01_project_inventory.py` through `08_final_validation.py` in number order.
2. Research analysis: `scripts/research/` (01 → 12), from input verification through differential expression (R scripts), cross-dataset validation, nested cross-validation, permutation test, final model and the literature-panel analysis.
3. App model: `webapp/backend/scripts/export_model.py` copies the final model into the app and writes its model card and CSV template.

Each script writes its outputs and a log; results in `final_research_results/` carry checksums in `MANIFEST.csv`.

## Team

Course OE3E40 · Guided by Prof. Sanjeev Narayana Sharma

Isha Yadav · Krishna Mundada · Shivendra Singh · Sarthak Tyagi · Wangchuk Hunder

## References

1. Dong X et al. *Nat Commun* 14, 5327 (2023): GSE218203.
2. NCBI GEO GSE339279: circular and linear non-coding RNA in ageing brains.
3. Zhang XO et al. *Cell* 159, 134 (2014): CIRCexplorer.
4. Ritchie ME et al. *Nucleic Acids Res* 43, e47 (2015): limma.
5. Law CW et al. *Genome Biol* 15, R29 (2014): voom.
6. Robinson MD et al. *Bioinformatics* 26, 139 (2010): edgeR.
7. Benjamini Y, Hochberg Y. *J R Stat Soc B* 57, 289 (1995): false discovery rate.
8. Zou H, Hastie T. *J R Stat Soc B* 67, 301 (2005): Elastic-Net.
9. Pedregosa F et al. *J Mach Learn Res* 12, 2825 (2011): scikit-learn.
10. Varma S, Simon R. *BMC Bioinformatics* 7, 91 (2006): nested cross-validation.
11. Ojala M, Garriga GC. *J Mach Learn Res* 11, 1833 (2010): permutation tests.

---

*Academic research prototype. Model outputs are research estimates, not a clinically validated diagnosis or medical recommendation.*
