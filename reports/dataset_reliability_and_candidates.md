# Dataset reliability assessment and candidate datasets

Date: 2026-11-19. Nothing was downloaded into the project, modified, merged or normalized for this report.
Proposed labels were **not** applied. Two small header-only range reads (≤30 KB, scratch space only) were used to confirm file layouts; they are marked where used.

---

## TASK 1 — Reliability and bias in GSE339279

### 1.1 Count reconciliation (the "4 unexplained samples")
The 128 matrix samples break down under the PROPOSED mapping as:
**101 AD + 11 Control + 4 "Other" (excluded by rule) + 12 ambiguous = 128.**
The four were the samples whose *proposed* label is "Other"; they would be excluded like the GEO "Other" samples. Nothing is unexplained.

Cross-tab of GEO label (rows) against proposed label (columns), all 128 samples:

| | AD | Control | Other | Total |
|---|---|---|---|---|
| GEO AD | 98 | 7 | 4 | 109 |
| GEO Control | 11 | 3 | 0 | 14 |
| GEO NA | 0 | 1 | 0 | 1 |
| GEO Other | 3 | 1 | 0 | 4 |

**Only 3 of the 14 GEO controls are controls under both mappings.** Among unambiguous samples, the two label sets agree on just 3 controls and 89 AD.

### 1.2 Confirmed vs suspected problems

**Confirmed** (verified directly from files or the source paper):

| # | Problem | Evidence |
|---|---|---|
| C1 | Recorded sex contradicts the data for 34/142 donors | 4 independent data files (total & poly(A)+ linear TPM, total & poly(A)− circRNA) agree with each other on 127–142/142, and all disagree with GEO `sex` on the same donors |
| C2 | Severe class imbalance | Matrix has 14 controls vs 109 AD (GEO). The majority-class baseline is already 88.6% accuracy |
| C3 | Controls are older and more often female than AD cases | Paper Table 1 (PMID 36795937, 207-donor parent cohort): control age 89.0 vs 76.9–84.6; female 47.6% vs 15–30% (p = 0.00037). True regardless of alignment |
| C4 | RNA quality differs by group | Same Table 1: controls skew to RIN > 6.9 (11/21) vs pure AD (21/79) |
| C5 | Mixed pathology | 65 of 109 GEO "AD" samples have vascular or Lewy body co-pathology |
| C6 | Age censored at "90+" | 17 samples |
| C7 | Strong male skew | Data-inferred sex: 100 M / 28 F in the matrix |
| C8 | Single centre, single tissue, single ancestry | BU ADRC hippocampus; parent cohort restricted to European ancestry (paper) |
| C9 | Submitter pre-filtering we cannot reproduce | 14 donors with metadata have no matrix column. circRNAs were pre-filtered to ≥ 26% detection (min 33/128). The paper instead used FPB > 0 in > 50% of samples and 207 donors, so GEO ≠ the published analysis set |
| C10 | Very sparse counts | Median nonzero back-splice count = 3 reads; 21% of nonzero values are 1 read |
| C11 | Post-mortem, end-stage tissue | Hippocampal neuronal loss in AD changes cell composition. circRNAs are neuron-enriched, so group differences can reflect cell loss rather than regulation |
| C12 | No internal independent validation | The poly(A)− and poly(A)+ libraries come from the same donors |
| C13 | No paper is linked to the GEO record | Related paper found by search (same lab and cohort): Puri et al. 2023, *Alzheimer's & Dementia*, doi:10.1002/alz.12960 |

**Suspected** (strong evidence, but unconfirmed by the submitters):

| # | Problem | Evidence and uncertainty |
|---|---|---|
| S1 | Whole metadata rows are offset from the data columns (+1 after ~library 1039, +2 from library 1082) | Sex: 140/140 agree with the offset, 106/140 without. RQN is predicted from expression only under the offset (r 0.75–0.81 vs 0.11–0.29). Two independent variables give the same break points |
| S2 | Diagnosis, age and batch are misassigned along with sex and RQN | Follows if S1 is a whole-row shift. Diagnosis itself cannot be tested directly without using the outcome |
| S3 | The exact break position near 1037–1039 | Sex alone cannot resolve it; 12 samples flagged ambiguous |
| S4 | Which side is wrong (GEO characteristics vs matrix column names) | All 4 processed matrices agree with each other, so the characteristics are more likely wrong. SRA raw reads were not checked |

### 1.3 Bias sources by type
- **Class imbalance:** 14 (GEO) or 11 (proposed) controls. Any per-circRNA estimate for controls rests on about 11–14 people, so false negatives and unstable effect sizes are expected.
- **Label reliability:** this is the dominant problem. Under GEO labels, up to 24 Control↔AD assignments are probably wrong, and with 14 controls that is catastrophic. Under the proposed labels, the correctness is inferred, not confirmed.
- **Batch:** 7 plates. Batch is a metadata field, so it **moves with the rows**: plate assignments for libraries ≥ 1039 are uncertain for the same reason. Under GEO labels, plates were mixed across diagnoses.
- **Age:** controls are about 8–12 years older (C3). circRNAs accumulate with age in brain, so age is a direct confounder of the AD effect. The 90+ censoring limits adjustment.
- **Sex:** controls are about 48% female vs about 15–30% in AD groups. Sex-linked and sex-differential circRNAs will masquerade as AD effects unless sex is modelled. The recorded sex field itself is wrong for 24% of donors.
- **RNA quality:** better in controls. circRNAs are resistant to exonucleases, so degradation inflates the circular:linear ratio in low-RQN (AD-enriched) samples. That would make a fake "AD up" signal.
- **Tissue and cell composition:** neuronal loss in AD hippocampus lowers neuron-derived circRNAs. Deconvolution or cell-type covariates are needed before calling something "regulated".
- **Selection:** a brain-bank cohort, neuropathologically confirmed, end-stage, European ancestry. Results may not transfer to living patients or other ancestries.

### 1.4 What the dataset can support
| Analysis | Supported? | Why |
|---|---|---|
| Differential expression | **Only after labels are confirmed.** Even then, exploratory power only for controls (n = 11–14) | DE with limma or edgeR plus covariates (age, sex, RQN, batch) is technically fine for counts. But with wrong labels, the tests are on noise |
| circRNA biomarker discovery | **Candidate nomination only** | A post-mortem tissue difference is a *tissue* marker of end-stage disease, not a diagnostic biomarker for living patients |
| Supervised ML | **Not credibly, on its own** | With 11–14 controls, cross-validated AUC is very imprecise (each control is ≈ 7–9% of the minority class). A 9:1 imbalance makes accuracy meaningless. Feature selection on 5,000 features × 11 controls overfits easily. At most a nested-CV feasibility estimate |
| Independent validation | **Not possible within GSE339279** | The same donors appear across library types. Validation needs another cohort (Task 2) |

### 1.5 Training on the proposed (unconfirmed) labels
1. **If the correction is right:** results are valid but rest on 11 controls. They are still weak, and others cannot reproduce them from GEO without our remapping.
2. **If the correction is partly wrong** (break position off by 1–2, or diagnosis entered differently from sex/RQN): some controls are mislabelled. With 11 controls, 2–3 wrong labels is 20–30% label noise in the minority class. That is enough to create or erase "biomarkers".
3. **Circularity risk:** the correction was *chosen* to make metadata RQN line up with expression-predicted RQN. Controls have higher RQN, so the remapping aligns labels with RQN-associated expression patterns by construction. A classifier can then score well by learning **RNA quality, not AD**. Under the proposed mapping, sex also aligns perfectly with chrX/chrY expression, and the female excess among controls becomes learnable as a "control signature".
4. **Reporting:** a model trained on unpublished, self-derived labels cannot be called validated. Every result would need a "labels inferred by the authors of this analysis" caveat.

**Bottom line for Task 1:** GSE339279 is valuable (the only public hippocampus circRNA matrix with disease labels). Until the submitters confirm the label mapping, it can only support exploratory, clearly caveated analysis. It cannot be the sole basis for a biomarker or ML claim.

---

## TASK 2 — Search performed

| Source | Query / method | Result |
|---|---|---|
| GEO (E-utilities, gds) | circRNA / "circular RNA" / back-splice × Alzheimer / dementia / cognitive impairment | 27 series (human ones listed below; the rest are rodent) |
| GEO (E-utilities, gds) | Alzheimer × human × high-throughput RNA-seq × brain terms | 462 series; 235 human with ≥ 16 samples, plus 6 known series added by hand |
| GEO sample records | For all 241: library strategy/selection, extraction protocol text, source, characteristics; classified rRNA-depleted vs poly(A) vs single-cell | ~25 human bulk brain-tissue AD series with rRNA depletion; poly(A)-selected series excluded (see footnote) |
| SRA run tables | For each shortlisted BioProject: layout, read length, depth, public/controlled | below |
| PubMed + PMC full text | Human AD brain circRNA studies (26 hits); data-availability statements read | Found controlled-access cohorts (NIAGADS NG00083, NG00059; Synapse MSBB) and the GSE339279 parent paper |

Footnote: excluded because the GEO protocol states poly(A) selection (circRNAs lack poly(A) tails and are depleted): GSE95587, GSE173955, GSE226901, GSE53699's non-brain parts, GSE144032, GSE113524, GSE276756, GSE273787, GSE327021. Also excluded: single-cell/single-nucleus, iPSC/organoid/cell-line, and sorted-cell studies.

**Correction to my earlier response:** I said GSE104704 has paired-end ~150 bp reads. Its own BioProject (PRJNA413568) has **single-end ~75 bp** runs (2.9 Gb median). The earlier figure came from a different project's run.

---

## TASK 3 — Candidate datasets (all verified on GEO/SRA on 2026-11-19 unless marked)

Read length is the SRA average per spot (for paired-end this is both mates combined). "Donors" are unique individuals, counted from sample IDs.

### A. Datasets that already contain circRNA measurements

| Parameter | **GSE339279** (current) | **GSE218203** | **GSE248417** (in SuperSeries GSE248423) | GSE186929 | GSE161435 |
|---|---|---|---|---|---|
| Title | Characterizing circular and linear non-coding RNA in human aging brains and their association with dementia | Circular RNAs in the human brain are tailored to neuron identity and neuropsychiatric disease | Whole transcriptome gene expression in AD patients [lncRNA] | Differential expression and functional analysis of circular RNA in AD | Identification of aberrant circRNAs in peripheral whole blood of patients with AD |
| Tissue | Hippocampus (bulk) | Laser-captured neurons; AD part = **temporal cortex (MTG) pyramidal neurons, layers V/VI** | Whole blood | Blood leukocytes | Plasma |
| Organism | Human | Human | Human | Human | Human |
| Technology | RNA-seq, paired-end (202 per spot) | RNA-seq, paired-end 2×75, HiSeq 2500, ~6.7 Gb/sample | RNA-seq, paired-end 2×150, ~12 Gb | Agilent circRNA array | Arraystar circRNA array |
| Library prep | rRNA-depleted total RNA (+ poly(A)± libraries) | Ribo-depleted total RNA, **linearly amplified** cDNA from 7–8 ng, TruSeq RNA v2 | Ribo-Zero rRNA removal (Epicentre) | — | RNase R |
| AD | 109 (GEO) / 101 (proposed) | 43 (TCPY) | 49 | 3 | 3 |
| Control | 14 (GEO) / 11 (proposed) | 40 (TCPY) | 49 | 4 | 3 |
| Other groups | 4 Other, 1 NA | SNDA dopamine neurons: 59 HC, 27 ILB, 18 PD; others 10 | — | — | — |
| circRNA data | Yes, FPB matrix (CLEAR); counts recoverable | **Yes, per-sample matrix** `GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz` (670 KB; header checked by a 30 KB range read: per-sample columns, IDs `chr_start_end`, no strand) | DE summary `GSE248417_circRNA_ADvsControl_deg.xlsx` (32 MB); **per-sample values not verified** | Array values | Array values |
| Raw data | SRA PRJNA1498080, 426 runs public (~1.25 TB) | SRA PRJNA902741: **TCPY 83/83 runs public** (~334 GB); SNDA-HC/ILB not public | SRA PRJNA1043721, 98 runs public | Agilent .txt | Arraystar .txt |
| Publication | Not linked on GEO. Parent cohort: Puri et al. 2023, *Alzheimer's & Dementia*, doi:10.1002/alz.12960 | Dong et al. 2023, *Nat Commun*, doi:10.1038/s41467-023-40348-0 | Paz et al. 2026, *Alzheimers Res Ther*, doi:10.1186/s13195-026-01977-x | None linked | Liu et al. 2020, *Front Aging Neurosci*, doi:10.3389/fnagi.2020.601965 |
| Limitations | Label misalignment suspected; 11–14 controls | Cell-type-specific (neurons), not bulk; amplified low-input RNA; filtered/"enriched" circRNA set only; normalized RPM (no counts) | Blood; GEO says 49/49 but the paper says 50/50 | n = 7 | n = 6; no age/sex |

### B. rRNA-depleted brain RNA-seq: circRNAs must be called from raw FASTQ

| Parameter | **GSE278723** | **GSE313307** | GSE261817 | GSE203206 | GSE53697 | GSE318560 | GSE67333 |
|---|---|---|---|---|---|---|---|
| Title | Differential Roles of Astrocytic CSF1 in AD and Cerebral Amyloid Angiopathy… | Systemic infections alter cortical transcriptional signatures in AD | Gene-expression profiling of individuals resilient to AD… | Transcriptomic profiling of sporadic AD patients | RNAseq in AD patients | Common pathogenic mechanisms in the hippocampus across neurodegenerative dementias… | Transcriptomics profiling of AD reveal novel molecular targets |
| Tissue | **Hippocampus** subfields CA1, CA2, CA3, CA4 + entorhinal cortex (5 per donor) | Prefrontal cortex | Superior frontal gyrus | Occipital lobe | DLPFC | **Hippocampus** | **Hippocampus** |
| Library | VAHTS Total RNA-seq (rRNA depletion) | Illumina Stranded Total RNA Prep | NEB rRNA depletion + Ultra II Directional | TruSeq Stranded Total, Ribo-Zero | TruSeq + RiboMinus | SMARTer Stranded Total v3 Pico (ZapR) | Ribo-Zero |
| Reads | PE, 300/spot, ~15 Gb/sample | PE, 266/spot, ~8.9 Gb | PE, 309/spot, ~6.5 Gb | PE, 152/spot, ~4.3 Gb | PE, 250/spot, ~14 Gb | PE, 116/spot, ~8.4 Gb | SE ~99 bp, ~17.7 Gb |
| AD (donors) | 14 AD + 16 AD+CAA | 113 (55 + 58 with infection) | 12 | 39 (20 LOAD, 19 EOAD) | 9 | 6 | 4 |
| Control (donors) | 14 | 89 (52 + 37 with infection) | 12 | 8 | 8 | 5 | 4 |
| Other | 6 CAA-only | — | 11 "resilient" | — | — | 5 DS dementia, 4 PD dementia | — |
| Samples | 248 (50 donors) | 202 (202 donors) | 35 (65 runs) | 47 | 17 | 20 | 8 |
| Processed data | Gene counts + sample info (**no circRNA**) | Raw + normalized gene counts (**no circRNA**) | Gene counts | Gene counts + metadata | Gene table | Gene counts | GTF only |
| Raw | SRA PRJNA1168520 public (~1.3 TB) | SRA PRJNA1378909 public (~572 GB) | PRJNA1089147 public | PRJNA839035 public | PRJNA232669 public | PRJNA1419230 public | PRJNA279526 public |
| Publication | Li et al. 2024, *Aging Dis*, doi:10.14336/AD.2024.10530 | Not linked on GEO (unverified) | de Vries et al. 2024, *Acta Neuropathol Commun*, doi:10.1186/s40478-024-01760-9 | Caldwell et al. 2022, *Mol Brain*, doi:10.1186/s13041-022-00963-2 | Scheckel et al. 2016, *eLife*, doi:10.7554/eLife.10421 | Crans et al. 2026, *NPJ Dement*, doi:10.1038/s44400-026-00075-x | Magistri et al. 2015, *J Alzheimers Dis*, doi:10.3233/JAD-150398 |
| Limitations | Only 14 controls; subfield dissections, not bulk; 1.3 TB | Clinical/infection confound; PFC not hippocampus; 572 GB | Small; "resilient" group | 8 controls; occipital (less affected) | Small; used in a 2024 circRNA paper | Very small | n = 8 |

### C. Excluded or low value after checking
| Accession | Reason |
|---|---|
| GSE104704 / GSE153873 / GSE159699 | Lateral temporal lobe, 12 AD / 10 old / 8 young; **single-end 75 bp, ~2.8 Gb**, so low back-splice yield. The three series are from the same group (Nativio 2018/2020) and likely share donors (**not verified**) |
| GSE110731 | PFC, Braak stages only (no AD/control label), SE 76 bp, 1.4 Gb |
| GSE125583 | Fusiform gyrus 219 AD / 70 control, but SE 50 bp, 1.7 Gb; library prep **not stated on GEO** |
| GSE261050 | Insula + BA32, 44 AD / 16 control donors, rRNA-depleted, but **no runs found in public SRA**; gene counts only |
| GSE140841 | BA9 + entorhinal cortex, KAPA RiboErase, about 35 AD / 24 control (donors inferred: no donor-ID field); **no runs found in public SRA** |
| GSE297551 | DLPFC 30/30 samples, but RNA was treated with the DART m6A-editing reaction before library prep |
| GSE311545, GSE350913 | Cell-culture studies (NPCs / iPSC), not patients |

### D. Controlled-access cohorts (application required; not on GEO)
| Cohort | Tissue | Library | AD / Control (as reported) | Access | Paper |
|---|---|---|---|---|---|
| Knight ADRC | Parietal cortex | TruSeq Stranded Total, Ribo-Zero Gold, PE 150 | 83 / 13 | NIAGADS **NG00083**; the page says *temporarily unavailable* (migration to DSS) | Dube et al. 2019, *Nat Neurosci*, doi:10.1038/s41593-019-0501-5 |
| MSBB (AMP-AD) | 4 cortical areas (BM10/22/36/44) | rRNA-depleted, SE 100 | BM44: 195 samples (Dube); Puri et al. used 195 AD / 76 control (definitions differ) | Synapse **syn3159438** (AD Knowledge Portal, data-use certificate) | Wang et al. 2018 (MSBB); Dube 2019; Puri 2023 |
| ACT (Aging, Dementia & TBI) | **Hippocampus** (+ cortex) | rRNA-depleted, PE 51 bp | 25 / 50 (as used by Puri 2023) | NIAGADS **NG00059** (DSS application) | Puri et al. 2023 (reanalysis) |

---

## TASK 4 — Compatibility with GSE339279

GSE339279 reference: bulk hippocampus, rRNA-depleted total RNA, PE ~100 bp, GRCh38, CIRCexplorer3/CLEAR, FPB values (counts recoverable).

| Dataset | Tissue | Library | Feature / unit | Class |
|---|---|---|---|---|
| GSE278723 | Hippocampus subfields | rRNA-depleted, PE 150 | Needs circRNA calling from FASTQ | **Partially compatible.** Closest match, but subfield dissection ≠ bulk hippocampus, a different kit, and a different cohort/brain bank. Could join a pooled analysis only after both datasets are re-processed from FASTQ with one pipeline, with a cohort term. **Best validation cohort.** |
| ACT NG00059 | Hippocampus | rRNA-depleted, PE 51 | FASTQ | Partially compatible; short reads lower back-splice detection. Controlled |
| GSE218203 (TCPY) | Cortical neurons (laser-captured) | Amplified, ribo-depleted | normRPM, `chr_start_end` | **Partially compatible.** Separate analysis only: a cell-type-specific profile vs bulk tissue; a different unit; strand missing from IDs |
| GSE313307 | PFC | Stranded Total, PE | FASTQ | Partially compatible; separate cohort for meta-analysis |
| GSE261817, GSE203206, GSE53697 | Cortex (SFG, occipital, DLPFC) | rRNA-depleted, PE | FASTQ | Partially compatible; small; meta-analysis only |
| Knight ADRC, MSBB | Cortex | rRNA-depleted | FASTQ / Synapse | Partially compatible; controlled |
| GSE318560, GSE67333 | Hippocampus | rRNA-depleted | FASTQ | Same tissue but n = 8–20, so too small to add evidence |
| GSE248417, GSE186929, GSE161435 | Blood / plasma | various | DE table / arrays | **Not compatible.** Different tissue; separate peripheral-biomarker question |
| GSE104704 family, GSE125583, GSE110731 | Cortex | SE 50–75, shallow | FASTQ | Not compatible for circRNA (too shallow / short) |

**No dataset is "highly compatible" for direct matrix concatenation.** Every candidate differs in tissue sampling, kit, or measurement unit. Combining them requires (1) re-calling circRNAs from FASTQ with one pipeline and (2) treating cohort as a factor, preferably through meta-analysis instead of pooling.

---

## TASK 5 — Recommendation

1. **Keep GSE339279**, as an *exploratory* hippocampus discovery cohort only. Two actions before relying on it:
   - (a) Ask the submitters to confirm the label mapping.
   - (b) **A cheap, decisive check we can run ourselves:** GSE339279's raw reads are public (426 runs). Streaming a few million reads for about 6–10 GSMs on each side of each break point, and counting chrY/XIST reads, tells us directly whether the GEO sample records or the processed-matrix column names are wrong. No full download is needed (about 1–2 GB of streamed reads in total).
2. **Download next (in this order):**
   - **GSE218203**: the processed circRNA matrix (670 KB) plus its series matrix. It gives immediate, independent circRNA-level evidence (43 AD / 40 controls) with no raw processing.
   - **GSE278723**: sample information now. FASTQs (~1.3 TB) only if we commit to raw processing, which needs a server or cloud (STAR needs ~32 GB RAM; a laptop is not realistic). One option is a single subfield (e.g. CA1: 30 AD-related donors [14 AD + 16 AD+CAA] / 12 controls) to cut the data by 5×.
   - **GSE313307** (~572 GB of FASTQ): the largest public cohort with controls (89). Worth it if raw processing is feasible.
   - Optionally apply for **MSBB** (Synapse) and **ACT NG00059** (NIAGADS). Approval takes weeks.
3. **Potentially combinable:** GSE339279 + GSE278723 (both hippocampus), and only after re-calling circRNAs from FASTQ for both with the same pipeline. Even then, meta-analysis is safer than pooling.
4. **Analyse independently:**
   - GSE218203 (neurons)
   - GSE313307, GSE261817, GSE203206, GSE53697 (cortex)
   - Blood datasets as a separate peripheral question
   Combine evidence by direction-of-effect replication and random-effects meta-analysis of per-circRNA log fold changes.
5. **Is the sample size enough?**
   - *Discovery:* GSE339279 alone (11–14 controls) is **not enough** for credible discovery or ML.
   - *Validation:* GSE218203 (40 controls) is enough to test a small pre-specified panel, with the caveat that it is a different tissue compartment. GSE278723 (14 controls) is the only same-tissue public validation set, and it is small.
   - *Realistic scope:* a pre-specified candidate panel (e.g. circHOMER1, circKCNN2, circDOCK1, circPICALM, circMAN2A1, circFMN1, which previous studies replicated) tested across 2–4 independent cohorts is achievable. A genome-wide ML biomarker trained on GSE339279 is not.
   - Any ML model should be trained on one cohort and tested on another. Report it as a tissue-level association, not a clinical biomarker.
