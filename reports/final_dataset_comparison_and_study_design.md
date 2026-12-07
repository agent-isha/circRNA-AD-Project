# Final dataset comparison and study design

**Project:** Establishing the role of circRNAs as biomarkers in Alzheimer's disease
**Date:** 2026-11-19 · **Builds on:** `reports/dataset_reliability_and_candidates.md` (Task 1 not repeated)
**Machine-readable tables:** `reports/final_dataset_comparison.csv` (candidates) · `reports/geo_screening_all_series.csv` (every GEO series screened)

**Ground rules followed:** nothing was downloaded into the project, merged, normalized or modified. Three files were inspected remotely, header only, via HTTP range requests (nothing saved): the GSE218203 matrix header, the GSE248417 circRNA workbook header (1.6 MB of 34 MB), and the GSE248417 gzip magic bytes. Every accession was opened on NCBI GEO/SRA on the date above. Counts marked *as reported* come from papers and were not verifiable at the source.

---

## 0. Final recommendation (update 2026-11-19, supersedes earlier sections where they differ)

Companion files:
- `reports/cohort_overlap_and_identifier_harmonization.md`: donor-level verification, overlap and ID mapping
- `reports/recommended_download_list.md`: the only files we need

Legend: [V] verified from primary records · [R] reported in a paper · [I] inference.

### 0.1 GEO screening, final counts [V]
**601 unique GEO series screened** (241 first pass + 365 second pass; 5 appeared in both). Every series lands in exactly one row (series-level, sums to 601). Cohort counts are in brackets.

| Outcome | GEO series | [Cohorts] |
|---|---:|---:|
| **Human brain, circRNA values already in GEO files**: GSE339279, GSE218203, GSE197505 (brain EVs) | 3 | [3] |
| **Human brain, circRNAs callable from public FASTQ** (AD + control, circRNA-compatible library): GSE278723, GSE313307, GSE261817, GSE203206, GSE282910, GSE53697, GSE318560, GSE67333, GSE285831, GSE163877, plus the Nativio family (GSE104704/GSE153873/GSE159699 with SuperSeries GSE104705/GSE153875) | 15 | [11] |
| **ENCODE RushAD total RNA-seq** (DLPFC; one GEO series per sample) | 42 | [1] |
| **Human blood/plasma, circRNA values in GEO**: GSE248417, GSE186929, GSE161435 | 3 | [3] |
| Same donors as an included cohort: GSE248422 | 1 | [0] |
| **Excluded, cannot reliably capture circRNAs**: single-cell/nucleus 104 · small-RNA/miRNA 15 · arrays without circRNA probes 14 · poly(A)-selected brain RNA-seq 10 · peripheral with non-compatible/unknown library 7 (ENCODE and GSE248422 small-RNA series are counted in their own rows) | 150 | — |
| ENCODE RushAD non-total assays (microRNA-seq 16, long-read 7) | 23 | — |
| **Insufficient metadata or unavailable data**: GSE261050, GSE140841 (raw not public); GSE110731, GSE144254 (no AD/control label); GSE125583, GSE184942 (library not stated); GSE193438 (two-kindred case study); GSE297551 (DART-modified RNA); GSE280268, GSE236562, GSE328648, GSE287651 (library not stated; not examined further); GSE154578 (fetch error) | 13 | — |
| Not relevant: no AD/dementia group, cell culture/iPSC only, not human, or a different design (e.g. GSE228459 myotonic dystrophy choroid plexus, GSE113524 somatic-mutation study, GSE53695 CLIP, GSE269906 spatial) | 351 | — |
| **Total** | **601** | |

**Headline numbers:**
- **Relevant human brain circRNA cohorts: 15** (3 with processed circRNA values + 12 callable from public FASTQ).
- **Human blood/plasma circRNA cohorts: 3** (plus GSE161199 found through the literature, not the screen). **No public CSF circRNA dataset was found.**
- **Excluded because they cannot capture circRNAs: 150 series** (173 including the ENCODE miRNA/long-read series).
- **Insufficient metadata or data: 13 series.**

### 0.2 The three main cohorts [V unless marked]

| | GSE339279 | GSE218203 (TCPY) | GSE248417 |
|---|---|---|---|
| Independent donors | 128 in matrix (142 in metadata) | **83** (of 197 samples / 186 subjects) | **97 usable**: 49 AD + 48 single-person controls; column `C8202_7603` matches two people |
| AD / control | 109 / 14 as published (suspected row offset) | 43 / 40 | 49 / 48 |
| Tissue | Bulk caudal hippocampus | LCM layer V/VI pyramidal neurons, MTG | Whole blood |
| Library | KAPA HyperPrep + RiboErase, PE ~101 | Ovation V2 amplified total RNA, PE 75 | Ribo-Zero + NEB directional, PE 150 |
| Pipeline / unit | CIRCexplorer3/CLEAR, FPB (counts recoverable) | CIRCexplorer2, RPM | find_circ + CIRI2, TPM per total circRNA reads |
| Build / IDs | GRCh38, with strand | **hg19** (GEO says hg38), no strand | GRCh38 `Chr:start-end`, no strand (**not hg19**) |
| Covariates | Age, sex (wrong for 34/142), RQN, plate; **no PMI** | Age, sex, PMI, RIN, Braak, batch in Supp Data S1; **RIN lower in AD** | Age, sex, race, MMSE in Table S1; **race separated by group (p = 3e-10)**, AD older |
| Diagnosis | Neuropathological | Neuropathological (NIA-Reagan) | Clinical (NINCDS-ADRDA) |

### 0.3 Overlap
- **No evidence of shared donors between the three** [R/I]: different source banks, and BU-ADRC is not among the BRAINcode banks; post-mortem brain vs living commercial-biobank participants.
- **Verified non-independence:** GSE248417 = GSE248422 donors. GSE339279 total = poly(A)± libraries = a subset of Puri 2023.
- A genotype-identity check from raw reads is the only definitive test. It is optional for a design that keeps cohorts separate.

### 0.4 Identifier harmonization
- **Update:** GSE218203 IDs turned out to be **hg19** (0-based start), not hg38 as GEO states, so it needs a hg19→hg38 liftover. GSE339279 and GSE248417 are GRCh38.
- GSE248417 coordinates match GSE339279 exactly for 3,343/5,296 circRNAs, with 0 matches at ±1 bp. That is the same 0-based-start convention [V].
- GSE218203's convention is unverified; test it on the full ID list after download.
- Match on the exact back-splice key `chrom:start0-end:strand`. Infer missing strand from exon-boundary host genes, and drop ambiguous or one-to-many keys.
- Never match by gene name or circBase ID. Full procedure: companion file §3.

### 0.5 Study design

| Role | Dataset | DE strategy |
|---|---|---|
| **Discovery** | GSE339279 total-RNA library, after the label question is resolved (submitters and/or the streamed-read sex check) | Recovered integer counts → `filterByExpr` → TMM (plus a sensitivity analysis with mapped-base depth) → limma-voom with age (+90+ flag), data-inferred sex, RQN, plate, and a cell-composition score. Contrasts: all-AD vs control (primary), pure AD vs control. If labels stay unresolved: run under both label sets and keep only concordant hits |
| **Independent validation** | GSE218203 TCPY (83 donors) | Data are RPM, not counts. Use limma on log2(RPM + small offset) with age, sex, PMI, RIN and batch from Supp Data S1, plus a sensitivity analysis excluding the 4 HC at Braak 4. **Test only the frozen discovery list**; success = same direction plus nominal p < 0.05, reported with effect sizes. Optional, stronger: re-call circRNAs from the 83 public FASTQs to get counts |
| **Exploratory (separate)** | GSE248417 blood (49 vs 48) | log2(TPM + offset), limma with age, sex and **race/ethnicity** as covariates. Report that ancestry confounding cannot be fully removed. Exclude `C8202_7603`. Test brain candidates only; no claims of brain validation |
| **Optional later cohorts** | GSE278723 (hippocampus), GSE313307 (PFC), ENCODE RushAD (DLPFC); controlled MSBB/Knight/ACT | Uniform FASTQ → circRNA pipeline (one aligner, one BSJ caller), then the same limma-voom model per cohort |
| **Must remain separate** | Brain vs blood; GSE248417 vs GSE248422; GSE339279 total vs poly(A)± libraries; SNDA samples of GSE218203 (not AD) | — |

- **Meta-analysis:** possible for **brain cohorts only**, on per-circRNA log2FC with SEs, using random effects (DerSimonian–Laird or REML) with I². Today that means GSE339279 + GSE218203 (k = 2, so heterogeneity estimates are unreliable and should be reported as direction-of-effect replication). It becomes a real meta-analysis once GSE278723 and/or GSE313307 are processed (k ≥ 3–4).
- **Machine learning:** **not justified as a biomarker claim with current data.**
  - Discovery has 11–14 controls.
  - The only independent brain cohort with circRNA values (GSE218203) is a different cell compartment and region, so a model trained on bulk hippocampus is not expected to transfer. A failure would be uninterpretable.
  - Blood has no second independent blood cohort with per-sample circRNA data, and the one we have is ancestry-confounded.
- **What is defensible now:**
  - (a) Within-cohort nested-CV feasibility estimates in GSE218203 (83) and GSE248417 (97) on a *pre-specified* panel, each compared with a covariates-only baseline and labelled exploratory.
  - (b) Revisit train-in-one / test-in-another ML once a second same-tissue cohort (GSE278723 or GSE313307) is processed.

**Bottom line:** keep GSE339279 as the discovery cohort (conditional on labels), validate in GSE218203, keep GSE248417 as a separate, heavily caveated blood arm, and do not start ML until a second same-tissue cohort exists.

---

## 1. GSE218203: verification (Priority 1)

| # | Question | Verified answer | Source |
|---|---|---|---|
| 1 | Accession / title | **GSE218203**: "Circular RNAs in the human brain are tailored to neuron identity and neuropsychiatric disease"; public 2023-04-01; BioProject PRJNA902741; SRA SRP408429 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218203) |
| 2 | All human? | **Yes.** 197/197 samples are *Homo sapiens*, molecule "total RNA" | GEO sample records |
| 3 | 43 AD / 40 control? | **Yes**, for cell type **TCPY**: 43 AD + 40 HC = **83 unique donors** (`source subjectid`), 1 library each (`rep1`). The other 114 samples are not AD-related: SNDA dopamine neurons (59 HC, 27 ILB, 18 PD), MCPY 3, PBMC 4, fibroblasts 3. 11 TCPY donors also gave SNDA samples, which only matters inside GSE218203 | GEO sample records; Dong et al. 2023 |
| 4 | Region / laser capture | **Laser-captured pyramidal neurons, layers V/VI of the middle temporal gyrus**: about 300 neurons per sample, Arcturus Veritas LCM, 7–8 ng RNA | Paper Methods |
| 5 | Technology | Linear amplification of total RNA (**Ovation RNA-seq V2**, random + 3′ priming, so non-poly(A) RNA is retained), TruSeq RNA v2 library, Illumina HiSeq 2500, paired-end 2×75, about 6.7 Gb per sample (median). circRNAs called with **TopHat-fusion + CIRCexplorer2** (incl. `--low-confidence`), kept if ≥ 2 unique back-spliced reads overall. A paired RNase R experiment (6 samples) defined **11,039 validated ("enriched") circRNAs** | GEO data-processing text; paper |
| 6 | Processed matrix? | **Yes:** [`GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz`](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218203/suppl/GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz) (670 KB). The header confirms one column per sample (column names like `AD_…_TCPY_11_rep1`). Downloaded 2026-11-19: **13,401 rows** (not 11,039 as I had guessed from the paper) | GEO FTP; header range read |
| 7 | Measurement | **Normalized RPM at back-splice sites**: not counts, not log-transformed. The exact RPM denominator (total vs mapped reads) is not stated on GEO | GEO data-processing text |
| 8 | IDs and harmonization | `chr1_10032075_10041228` = chrom_start_end on **hg38**, **no strand**, no host gene. GSE339279 uses `chr:start-end:strand:transcript` (GRCh38, CIRCexplorer family). Matching on coordinates is feasible. Still to check after download: (a) the start convention, by testing exact vs ±1 bp overlap; (b) strand, inferred from host gene annotation (ambiguous only where genes overlap on opposite strands) | Header range read |
| 9 | Clinical metadata | GEO has **only** `disease state`, `cell type`, `batch`, `replicate` and IDs: **no age, sex, PMI or RIN on GEO.** The paper says these are in **Supplementary Data 1** (MOESM4; not downloaded). TCPY batches 10 and 11 are balanced by diagnosis (batch 10: 18 AD/18 HC; batch 11: 25/22). Inclusion criteria: AD by NIA-Reagan; PMI ≤ 48 h (median 3 h for temporal cortex); RIN ≥ 6 (median 7.4) | GEO; paper |
| 10 | Can it validate GSE339279? | **Yes, as an independent cohort (class B), with limits.** It comes from different brain banks (BRAINcode). Raw reads for all 83 TCPY runs are public. **But** it measures neurons, not bulk hippocampus, after low-input linear amplification and in a different region. Bulk-tissue circRNA changes that reflect neuronal *loss* will not appear here, and neuron-intrinsic changes may be diluted in bulk. Effect sizes are therefore not comparable. Use it to test the **direction of change** for a **pre-specified** short list, not to merge |

---

## 2. GSE248423 vs GSE248417 vs GSE248422 (Priority 3)

| Accession | What it is | circRNA? | Verified details |
|---|---|---|---|
| [**GSE248423**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248423) | **SuperSeries** (container); 196 sample records = exactly the union of the two SubSeries; no files of its own | via GSE248417 | Public 2026-03-11; PMID 41620770 |
| [**GSE248417**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248417) | Long RNA-seq of **whole blood** (PAXgene), **49 AD + 49 controls** (98 donors) | **Yes** | Library: Ribo-Zero rRNA removal → NEBNext Ultra Directional, PE 2×150, about 12 Gb, so circRNA-compatible. circRNAs called with **find_circ + CIRI2** (GRCh38, Ensembl 82). [`GSE248417_circRNA_ADvsControl_deg.xlsx`](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE248nnn/GSE248417/suppl/GSE248417_circRNA_ADvsControl_deg.xlsx) has 106 columns: circRNA ID (circBase `hsa_circ_…`), mean read counts, log2FC, p, padj, plus **98 per-sample `_tpm` columns**. TPM here = reads × 10⁶ / *total circRNA reads in the sample*. Each GSM's `description` gives the column ID (e.g. `AD8355`), so labels can be mapped. SRA PRJNA1043721 is public |
| [**GSE248422**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248422) | Small-RNA-seq of the **same 98 donors** | **No** | Size-fractionated miRNA-seq; DE workbook only. Same people, so **not** an independent cohort |

Discrepancy resolved (update): the paper's Table S1 lists 50 + 50 subjects. **AD8655** is absent from GEO, and the GEO control column **`C8202_7603`** matches two Table S1 controls (C8202, C7603), so it is not a single donor. Usable: **49 AD vs 48 controls**. Table S1 also shows severe race/ethnicity separation (AD 63% Hispanic vs controls 90% Caucasian, p = 3 × 10⁻¹⁰) and older AD participants (72 vs 68, p = 0.001). The `Chr:start-end` column is GRCh38, not hg19 (see §0.4).

---

## 3. Systematic GEO search (Priority 2)

Searches (NCBI E-utilities, `gds`, 2026-11-19):
1. circRNA / circular RNA / back-splice × AD / dementia / cognitive impairment: 27 series
2. AD × human × high-throughput RNA-seq × brain terms: 462 series (235 human with ≥ 16 samples, screened first)
3. AD / MCI / dementia × human × "non-coding RNA profiling by array"
4. AD / MCI × human × blood / plasma / serum / CSF / EV × sequencing or ncRNA array
5. circRNA × human × brain / neurodegeneration (any disease)

Every unique human series from searches 2–5 that had not been screened (incl. those with < 16 samples) was then screened from its GEO **sample records**. The script reads library strategy/selection, extraction-protocol text, source and characteristics, and classifies rRNA-depletion vs poly(A) vs single-cell vs cell culture vs tissue. The per-series outcome is in `reports/geo_screening_all_series.csv`; the summary is in section 3a (filled from that screen).

**Rules applied:**
- Poly(A)-selected → excluded for circRNA (the poly(A) tail is absent on circRNAs).
- Single-cell/nucleus, iPSC/organoid/cell line, animal-only, no disease label → classified separately, not used.
- A different brain region is **not** a reason to exclude. Region affects *integration* (A) but not *independent validation* (B).

### 3a. Screening result (all 601 unique human-or-candidate series)

| Outcome | Series |
|---|---:|
| No AD/dementia group in sample records | 262 |
| Single-cell / single-nucleus | 104 |
| Cell culture / iPSC / organoid only | 65 |
| Small-RNA / miRNA only | 33 |
| Expression array without circRNA probes | 14 |
| Other / unclear design | 12 |
| Peripheral, library not circRNA-compatible or unknown | 7 |
| Not human | 5 |
| Brain tissue, poly(A)-selected (explicit) | 4 |
| Brain tissue, library prep not stated (reviewed by hand; most are poly(A) or not AD-vs-control) | 29 |
| **Brain tissue, rRNA-depleted / total RNA (circRNA from FASTQ possible)** | **60** (42 are one-sample ENCODE RushAD series; see below) |
| **Already contain circRNA data** (GSE218203, GSE186929, GSE161435) | **3** |
| **Peripheral, circRNA-compatible library** (GSE248417; GSE228459 choroid plexus, which is myotonic dystrophy-focused with only 4 AD) | **2** |
| Fetch error (GSE154578, TREM2 mutation study in cells; not a tissue candidate by title) | 1 |

All rule-based categories, plus the manual classification of every series examined by hand (97 rows), are in `reports/geo_screening_all_series.csv`. The rule-based category is a triage aid, and manual review overrides it. Four "library not stated" series were not examined further: GSE280268, GSE236562, GSE328648, GSE287651.

**Found in this final pass (not in the earlier report):**
- **ENCODE RushAD collection.** 120 ENCODE4 total RNA-seq experiments of **dorsolateral prefrontal cortex from 118 Rush donors**, each deposited in GEO as its own one-sample series (e.g. [GSE219522](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219522)).
  - **Labels:** ENCODE biosample records give 42 Alzheimer's disease, 33 MCI and 4 cognitive impairment; 41 have **no disease term**. Their control status is implied, not stated.
  - **Reads:** single-end 101 bp, HiSeq 2500, ~2 GB FASTQ per sample.
  - **Data:** public; gene/transcript quantifications only, no circRNAs.
  - Portal: [ENCODE search](https://www.encodeproject.org/search/?type=Experiment&internal_tags=RushAD&assay_title=total+RNA-seq).
  - Class **B (weak)**: independent and reasonably large, but control status must be confirmed and SE 101 reads lower back-splice yield.
- **GSE282910:** inferior temporal gyrus, 20 AD across tau-propagation strata / 8 controls, QIAseq FastSelect rRNA depletion, PE 2×150, ~9.5 Gb; Chongtham et al. 2025, *Mol Psychiatry*, doi:10.1038/s41380-025-02998-y. Class **C** (8 controls).
- **GSE285831:** laser-captured layer III pyramidal neurons, BA9, 7 AD / 8 CTR / 5 MCI, SMARTer Total Pico v3. Class **C**.
- **GSE184942:** hippocampus 5 AD / 5 control, PE 2×150, library not stated; Gao et al. 2022, *Brain Pathol*, doi:10.1111/bpa.13047. Class **C**.
- **GSE163877:** MTG 3 AD / 4, FastSelect, SE; Potemkin et al. 2022, *Sci Rep*, doi:10.1038/s41598-021-04209-4. Class **C**.
- **GSE193438:** 4 regions × AD / HC / LBD from a two-kindred case study (very few individuals); Palmieri et al. 2022, *Biomedicines*, doi:10.3390/biomedicines10071687. Class **D**.
- **GSE144254:** APOE-stratified frontal cortex with no AD-vs-control label. Class **D**.

---

## 4. Published human AD circRNA studies beyond GEO (Priority 4)

| Study | Tissue / cohort | AD / control | circRNA technology | Data availability (checked in paper) | Independent of GSE339279? | Use |
|---|---|---|---|---|---|---|
| **Dube et al. 2019**, *Nat Neurosci*, doi:10.1038/s41593-019-0501-5 | Knight ADRC parietal cortex (discovery); MSBB BM44 + 3 regions (replication); DIAN ADAD | 83 / 13 (Knight); MSBB BM44: 195 samples = 40 controls, 89 definite, 31 probable, 35 possible AD (*as reported*) | rRNA-depleted RNA-seq (TruSeq Stranded Total, Ribo-Zero Gold, PE 150) → CIRCexplorer2; MSBB SE 100 | Knight: NIAGADS **NG00083** (controlled; the page currently says *temporarily unavailable*, DSS migration). MSBB: Synapse **syn3159438** (controlled) | Yes | **B**: the strongest prior cortical circRNA evidence; its replicated circRNAs are the obvious pre-specified panel |
| **Puri et al. 2023**, *Alzheimer's & Dementia*, doi:10.1002/alz.12960 | BU ADRC hippocampus (207 donors); MSBB BM44; ACT hippocampus | 182 / 21 (BU, as reported); MSBB 195 / 76; ACT 25 / 50 | rRNA-depleted RNA-seq → STAR + CIRCexplorer3, FPB, limma | BU data = GSE339279 (subset); MSBB Synapse; ACT NIAGADS **NG00059** | **BU: No** (parent cohort). ACT and MSBB: yes | BU cohort is **not** validation. ACT = **A (conditional)**: the only other hippocampus rRNA-depleted cohort |
| **Dong et al. 2023**, *Nat Commun*, doi:10.1038/s41467-023-40348-0 | Laser-captured neurons (BRAINcode) | TCPY 43 / 40 | Ovation V2 + CIRCexplorer2 | GEO GSE218203 (matrix + public TCPY FASTQ) | Yes | **B** (section 1) |
| **Arizaca Maquera et al. 2023**, *Front Mol Neurosci*, doi:10.3389/fnmol.2023.1141079 | Entorhinal + frontotemporal cortex across Braak I–VI (U. Kentucky) | Braak-stage design (no simple AD/control count stated in abstract) | RNase R-treated, rRNA-depleted Illumina; Nanopore for poly(A)+ | Statement says "online repositories", but **no accession found in the full text** (not verified) | Yes | C (if data can be located) |
| **Smukowski et al. 2024**, *PLoS Genet*, doi:10.1371/journal.pgen.1011359 | Synaptosomes + homogenate, PFC (23 donors) and temporal (16) | not extracted | RNA-seq | Only **mouse** data deposited (GSE237258); human data not found | Yes | D (human data unavailable) |
| **Gao et al. 2024**, *J Mol Neurosci*, doi:10.1007/s12031-024-02236-0 | DLPFC | 9 / 8 | Reanalysis of GSE53697 (CIRI2 + CIRCexplorer2) | Uses GEO GSE53697 | Yes | Same data as GSE53697 (C) |
| **Lo et al. 2020**, *RNA Biol*, doi:10.1080/15476286.2020.1783487 | MSBB 4 regions (187/166/138/158 samples after QC) + GSE104704 | per severity | Reanalysis | Synapse syn3159438 / syn2580853 | Not a new cohort | Shows MSBB is usable for circRNAs |
| **Bigarré et al. 2021**, *Brain Behav*, doi:10.1002/brb3.2048 | Middle temporal cortex | RNA-seq screen n = 20; qPCR n = 100 | RNA-seq + RT-qPCR | "Available from the corresponding author upon request" | Yes | D (not public) |
| **Cervera-Carles et al. 2020**, *Neurobiol Aging*, doi:10.1016/j.neurobiolaging.2020.03.017 | Brain (sporadic/familial AD, FTLD) | not extracted (no PMC full text) | RT-qPCR of 8 circRNAs | Not checked | Yes | Literature support for the panel (circHOMER1, circDOCK1, circFMN1, circKCNN2, circRTN4, circMAN2A1, circMAP7, circPICALM) |
| **Urdánoz-Casado et al. 2022 / 2023**, *Int J Mol Sci*, doi:10.3390/ijms23147682 · 10.3390/ijms24054308 | Entorhinal cortex | not extracted | RT-qPCR (circTREM2, circAPP) | Not deposited | Yes | Literature support only |
| **Paz et al. 2026**, *Alzheimers Res Ther*, doi:10.1186/s13195-026-01977-x | Whole blood | 49 / 49 (GEO) | find_circ + CIRI2 | GEO GSE248417 | Yes | **C** |
| **Liu et al. 2020**, *Front Aging Neurosci*, doi:10.3389/fnagi.2020.601965 | Plasma (GEO) / "whole blood" (title) | 3 / 3 | Arraystar V2 | GEO GSE161435 | Yes | C |
| Piscopo et al. 2022, *Int J Mol Sci*, doi:10.3390/ijms232113232 | Plasma | 5 / 5 pilot (+ validation) | Arraystar V2 + qPCR | "Available upon reasonable request" | Yes | D (not public) |
| Ren et al. 2022, *Biomark Res*, doi:10.1186/s40364-022-00405-0 | Whole blood/plasma, Xuanwu Hospital; 3 datasets | 20/20, 63/61, 60 AD / 58 controls (+ other dementias) (*as reported*) | Sequencing pilot + panel | "Available from the corresponding author on reasonable request" | Yes | D (not public); a useful literature comparator |
| Garofalo et al. 2020, *Int J Mol Sci*, doi:10.3390/ijms21249500 | Blood | 6 / 11 (+6 PD) | Total RNA-seq | GEO GSE161199 | Yes | C |
| Luo et al. 2023, *Aging Dis*, doi:10.14336/AD.2022.0607 | Brain EVs, frontal cortex | 8 / 10 | EV long-RNA-seq | GEO GSE197505 (circRNA workbook) | Yes | C |
| Toden et al. 2020, *Sci Adv*, doi:10.1126/sciadv.abb1654 | Plasma cf-mRNA | 126 / 115 (BioProject description) | Exome hybrid capture | SRA PRJNA574438 (match by title/cohort) | Yes | D (capture library) |

---

## 5. Final comparison table (Priority 5)

Full version with links, read layout, units, IDs and access: `reports/final_dataset_comparison.csv`.

| Accession / Study | Tissue | AD n | Control n | Technology | Library preparation | circRNA matrix available | Independent cohort | Compatibility |
|---|---|---:|---:|---|---|---|---|---|
| GSE339279 | Hippocampus | 109 (101*) | 14 (11*) | RNA-seq PE | rRNA-depleted total | Yes (FPB; counts recoverable) | reference | **A** (discovery; labels unconfirmed) |
| GSE278723 | Hippocampus subfields + EC | 30 donors | 14 donors | RNA-seq PE150 | VAHTS total, rRNA-depleted | No (FASTQ) | Yes | **A (conditional)** |
| NIAGADS NG00059 (ACT) | Hippocampus | 25† | 50† | RNA-seq PE51 | rRNA-depleted | No (FASTQ, controlled) | Yes | **A (conditional)** |
| GSE218203 (TCPY) | MTG pyramidal neurons (LCM) | 43 | 40 | RNA-seq PE75 | Ovation V2 amplified total RNA | **Yes** (normRPM) | Yes | **B** |
| GSE313307 | Prefrontal cortex | 113 | 89 | RNA-seq PE | Illumina Stranded Total | No (FASTQ) | Yes | **B** |
| Knight ADRC (NG00083) | Parietal cortex | 83† | 13† | RNA-seq PE150 | Ribo-Zero Gold | Per paper (access blocked) | Yes | **B** |
| MSBB (syn3159438) | 4 cortical areas | 155† (BM44) | 40† (BM44) | RNA-seq SE100 | rRNA-depleted | No (FASTQ/BAM, controlled) | Yes | **B** |
| GSE261817 | Superior frontal gyrus | 12 | 12 | RNA-seq PE | NEB rRNA depletion | No (FASTQ) | Yes | **B** (weak) |
| GSE203206 | Occipital lobe | 39 | 8 | RNA-seq PE | TruSeq Total Ribo-Zero | No (FASTQ) | Yes | **B** (weak) |
| ENCODE RushAD (120 expts) | DLPFC | 42 | 41‡ | RNA-seq SE101 | ENCODE total RNA-seq | No (FASTQ) | Yes | **B** (weak) |
| GSE248417 | Whole blood | 49 | 48§ | RNA-seq PE150 | Ribo-Zero | **Yes** (per-sample TPM) | Yes | **C** |
| GSE197505 | Brain EVs (frontal) | 8 | 10 | RNA-seq PE | EV total RNA | Yes (workbook; unopened) | Yes | C |
| GSE53697 | DLPFC | 9 | 8 | RNA-seq PE | RiboMinus | No (FASTQ) | Yes | C |
| GSE318560 | Hippocampus | 6 | 5 | RNA-seq PE | SMARTer Total Pico v3 | No (FASTQ) | Yes | C |
| GSE67333 | Hippocampus | 4 | 4 | RNA-seq SE | Ribo-Zero | No (FASTQ) | Yes | C |
| GSE104704 / 153873 / 159699 | Lateral temporal lobe | 12 | 10 | RNA-seq SE75 | DSN / NEB rRNA depletion | No | Yes | C |
| GSE161199 | Blood | 6 | 11 | RNA-seq PE | Total RNA | No | Yes | C |
| GSE282910 | Inferior temporal gyrus | 20 | 8 | RNA-seq PE150 | FastSelect rRNA depletion | No (FASTQ) | Yes | C |
| GSE285831 | BA9 layer III neurons (LCM) | 7 | 8 | RNA-seq PE | SMARTer Total Pico v3 | No (FASTQ) | Yes | C |
| GSE184942 | Hippocampus | 5 | 5 | RNA-seq PE150 | not stated | No (FASTQ) | Yes | C |
| GSE163877 | Middle temporal gyrus | 3 | 4 | RNA-seq SE | FastSelect | No (FASTQ) | Yes | C |
| GSE186929 | Blood leukocytes | 3 | 4 | circRNA array | Agilent-078298 | Yes | Yes | C |
| GSE161435 | Plasma | 3 | 3 | circRNA array | Arraystar V2, RNase R | Yes | Yes | C |
| GSE125583 | Fusiform gyrus | 219 | 70 | RNA-seq SE50 | not stated | No | Yes | D |
| GSE110731 | PFC | — | — | RNA-seq SE76 | RiboErase | No | Yes | D |
| GSE261050 | Insula + BA32 | 44 donors | 16 donors | RNA-seq | FastSelect rRNA depletion | No; raw not public | Yes | D |
| GSE140841 | BA9 + EC | ~35 | ~24 | RNA-seq | RiboErase | No; raw not public | Yes | D |
| GSE297551 | DLPFC | 30 samples | 30 samples | DART + SMARTer | modified RNA | No | Yes | D |
| GSE193438 | 4 regions (kindred cases) | 16 samples | 16 samples | RNA-seq PE | RiboCop | No | Yes | D |
| GSE144254 | Inferior frontal cortex | — | — | RNA-seq | Ribo-Zero Gold | No | Yes | D |
| PRJNA574438 | Plasma cf-mRNA | 126† | 115† | exome capture | hybrid selection | No | Yes | D |
| GSE248422 | Blood | 49 | 49 | small-RNA-seq | size fractionation | No | **No** (same donors as GSE248417) | D |
| GSE339279 poly(A)± libraries | Hippocampus | same | same | RNA-seq | poly(A)−/poly(A)+ | Yes | **No** (same donors) | D |
| Puri 2023 BU ADRC parent cohort | Hippocampus | 182† | 21† | RNA-seq | rRNA-depleted | via GSE339279 | **No** (superset) | D |
| GSE311545 / GSE350913 | Cell cultures | — | — | RNA-seq | various | partly | n/a | D |

\* proposed mapping, unconfirmed · † as reported in a paper or BioProject description, not verified at source · ‡ no disease term in ENCODE record; control status implied, not stated · § 48 single-donor controls; one GEO column (`C8202_7603`) matches two people and is excluded.

### Why each class

- **A: potentially suitable for direct integration.** Same tissue (hippocampus) and a circRNA-compatible library, so after **re-calling circRNAs from FASTQ for every dataset with one pipeline** (same aligner, BSJ caller, annotation, filters), samples could share a model with a cohort term.
  - *GSE339279* is the reference.
  - *GSE278723* uses subfield dissections (CA1–CA4, EC) rather than bulk tissue, so a donor-level summary or one matched subfield is needed.
  - *ACT NG00059* has 51 bp reads, which reduce back-splice detection, and controlled access.
  - Even for A, the **primary** analysis should be per-cohort plus meta-analysis. Pooling is a secondary check.
- **B: independent validation, not integration.** An independent donor set with circRNA-compatible data, but a different region, cell compartment, protocol or unit. Use it to test whether pre-specified candidates replicate in **direction** (and roughly in effect), never concatenate matrices.
  - GSE218203 is ready now; the others need FASTQ processing or an access application.
  - GSE261817 and GSE203206 are "weak" B because of small or unbalanced control groups.
- **C: separate exploratory analysis.**
  - Blood, plasma and EV datasets answer a different question: a *peripheral* biomarker, not a brain change.
  - Tiny brain datasets (n ≤ 17) and shallow single-end datasets can add direction-of-effect support but no statistical weight.
- **D: not suitable.** No AD/control labels; raw data not public; the library destroys or doesn't capture back-splice junctions (exome capture, DART-modified RNA, short shallow SE50); the same donors as another dataset; or no patients.

---

## 6. Recommended study design (Priority 6)

### 6.1 Discovery
- **Cohort:** GSE339279 total-RNA library (bulk hippocampus).
- **Gate:** before any discovery result is reported, resolve the label question. Ask the submitters, *and/or* run the raw-read sex check described in the Task 1 report (stream a small subset of reads for samples flanking the suspected break points; about 1–2 GB).
- **Fallback if unresolved:** run discovery under **both** label sets and carry forward only circRNAs significant under both. State that this is a robustness check, not a fix.
- **Avoid circularity:** do not use RQN-correlated features to choose the labels and then test them. Report the label provenance alongside every result.

### 6.2 Differential expression
- **Input:** recovered integer back-splice counts, not FPB.
- **Filtering:** edgeR `filterByExpr` (or an equivalent count + detection rule) applied **without labels beyond group size**.
- **Normalization:** TMM, using circRNA library size *and* a sensitivity analysis with mapped-base depth (from FPB), because a global circRNA shift between groups is plausible biology.
- **Model:** `voom`/limma or edgeR QL with covariates **age (with a 90+ indicator), sex (data-inferred), RQN, batch (plate)**, plus a cell-composition estimate, e.g. neuronal/glial marker scores from the matched linear TPM. Adjusting for cell composition separates "neurons lost" from "circRNA regulated".
- **Contrasts:** all-AD vs control (primary); pure AD vs control (sensitivity). Dementia subtypes (VaD, LBD) are reported descriptively.
- **Outputs:** log2FC with CI, p, BH-FDR. Expect few FDR hits with 11–14 controls. Report honestly and rank by effect size and consistency instead of p alone.

### 6.3 Cross-dataset validation
1. **Freeze a candidate list before looking at validation data.** It should combine (a) the top GSE339279 circRNAs that survive both label sets and (b) prior replicated circRNAs (Dube 2019 / Cervera-Carles 2020: circHOMER1, circKCNN2, circDOCK1, circFMN1, circRTN4, circMAN2A1, circMAP7, circPICALM).
2. **Harmonize IDs:**
   - Map every dataset to GRCh38 back-splice coordinates `chrom:start-end:strand`.
   - Test 0/1-based offsets empirically (exact vs ±1 bp overlap).
   - Infer strand from the host gene where it is missing (GSE218203).
   - Convert circBase IDs (hg19; GSE161435, GSE248417) using circBase coordinates plus liftover.
   - Never match by host-gene name alone: one gene can host many circRNAs.
3. **Validate per cohort.** Same contrast and covariates where available; test direction plus nominal significance for the frozen list only.
   - Order: GSE218203 TCPY (available now) → GSE278723 (hippocampus) → GSE313307 (PFC) → ENCODE RushAD (DLPFC) → MSBB / Knight / ACT if access is granted.
4. **Combine** with random-effects meta-analysis of per-circRNA log fold changes and report heterogeneity (I²). Tissue/compartment differences make heterogeneity expected, so a fixed-effects pooled p would overstate certainty.
5. **Keep blood (GSE248417) as a separate arm:** does a brain candidate also differ in blood? Do not claim the blood signal validates the brain signal, or the reverse.

### 6.4 Biomarker selection
Shortlist rules:
- Significant in discovery under both label sets.
- Same direction in ≥ 2 independent cohorts (B or A).
- Detectable (median count ≥ a pre-set threshold) in the validation tissue.
- Not explained by host-gene linear expression or cell composition (circular-to-linear ratio and composition-adjusted models).
- Supporting criterion, not required: a known back-splice junction (circBase/circAtlas).

Wording: these are **tissue-level, post-mortem associations**. A diagnostic biomarker would additionally need detection in an accessible fluid and a prospective study, which is outside this project.

### 6.5 Machine learning (conditional)
- **Is it justified?** Only if ≥ 2 independent cohorts with ≥ ~30 controls each can be harmonized. Today GSE218203 (40 controls; processed matrix) meets this, and GSE313307 (89 controls) and ENCODE RushAD (~41 presumed controls) would, after FASTQ processing. GSE339279's 11–14 controls do not support model *training* on its own.
- **Design:**
  - Train in one cohort and test in a *different* cohort (leave-one-cohort-out).
  - All preprocessing, filtering and feature selection go **inside** nested cross-validation.
  - Restrict features to the frozen panel (≤ 10–20 circRNAs).
  - Models: logistic regression with L2/elastic net as the main model; random forest/SVM only as comparisons. Skip XGBoost at this sample size.
  - Baselines: majority class, and a covariates-only model (age + sex + RQN). If circRNAs don't beat the covariates model, there is no biomarker signal.
  - Metrics: ROC-AUC and PR-AUC with bootstrap CIs, balanced accuracy, sensitivity, specificity and a confusion matrix at a threshold fixed in training.
- **Expectation:** cross-tissue transfer (neurons → bulk hippocampus → cortex) will lower performance. Report that as a finding, not a failure.

### 6.6 Explicit handling of the main threats

| Threat | Handling |
|---|---|
| Tissue / compartment differences | No cross-tissue concatenation. Per-cohort models; random-effects meta-analysis; tissue reported as a stratum; a cell-composition covariate in bulk tissue |
| Sequencing protocols | Re-call circRNAs from FASTQ with one pipeline for every raw-data cohort. Use the GSE218203 / GSE248417 processed values only for within-cohort tests |
| Feature annotation | Coordinate-based GRCh38 keys; empirical offset test; strand inference; circBase liftover; no gene-name matching |
| Batch effects | Batch/plate as a model covariate within cohort; cohort as a random effect across cohorts. No ComBat across cohorts with different tissues: it would remove real biology along with the batch |
| Sample imbalance | Report the minority-class n with every result; balanced metrics; no oversampling before splitting; stratified folds; prefer effect-size consistency over p-values |
| Label reliability (GSE339279) | Resolve before discovery claims; dual-label robustness; never use RQN/sex-derived features to define labels and then test them |
| Same-donor libraries | poly(A)± libraries, GSE248422 and the Puri parent cohort are never counted as validation |

### 6.7 Order of work (each step needs your approval)
1. Resolve GSE339279 labels (submitter contact and/or the raw-read sex check).
2. Download the GSE218203 matrix + series matrix (< 1 MB) and the paper's Supplementary Data 1 (age/sex/PMI/RIN).
3. Finish Stage 4–5 on GSE339279 (filtering, normalization, outlier QC) under the label decision.
4. Decide on compute for FASTQ re-processing (GSE278723 ~1.3 TB, GSE313307 ~572 GB). A server or cloud is needed: STAR needs ~32 GB RAM. Optionally apply for MSBB / NIAGADS access.
5. DE → frozen candidates → cross-cohort validation → (conditional) ML.
