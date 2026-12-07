# Cohort verification, donor overlap and circRNA identifier harmonization

Date: 2026-11-19. Scope: GSE339279, GSE218203, GSE248417 (and GSE248422 as a non-independent companion).
Nothing was downloaded into `data/`, merged or modified. Verification used GEO records, SRA run tables, publications, and header-only remote reads:
- GSE218203 matrix header
- GSE248417 workbook header + shared-strings part (IDs, coordinates and column names only, no expression values; 1.6 MB of 34 MB fetched)
- GSE218203 Supplementary Data 1 (3.2 MB metadata workbook, read in memory, not saved)

Legend: **[V]** = verified from a primary record in this session · **[R]** = as reported in the paper, not re-derivable here · **[I]** = inference.

---

## 1. Cohort facts

| Item | GSE339279 | GSE218203 (AD/HC part = TCPY) | GSE248417 |
|---|---|---|---|
| Independent donors | **142** donors in metadata; **128** in the circRNA matrix [V] | **83** TCPY donors (43 AD, 40 HC), 1 library each [V] | **98 GEO samples = 49 AD + 48 single controls + 1 column (`C8202_7603`) matching two Table S1 controls** [V]; Table S1 lists 50 AD + 50 controls; AD8655 is not on GEO [V] |
| AD / control (as published) | 109 AD-related (44 AD, 36 AD+VaD, 29 AD+LBD) / 14 Control (GEO labels) [V]; **mapping suspect**, see Task 1 report | 43 AD / 40 HC [V] | 49 / 49 [V] |
| Other groups | 4 Other, 1 NA [V] | Outside TCPY: SNDA 59 HC / 27 ILB / 18 PD; MCPY 3; PBMC 4; FB 3 [V] | none [V] |
| Diagnosis basis | Neuropathological (BU-ADRC; NIA-Reagan per parent paper) [R] | NIA-Reagan [R]; Braak in Supp Data S1 [V]: AD Braak 5–6; HC Braak 0–4 (**4 HC at Braak 4**) | Clinical: NINCDS-ADRDA + MMSE < 25 + ADAS-Cog > 13; controls MMSE > 28 [R] |
| Tissue / region | Caudal hippocampus (level of the lateral geniculate nucleus), bulk [V] | Laser-captured layer V/VI pyramidal neurons, middle temporal gyrus, ~300 cells/sample [R] | Whole blood, PAXgene [V] |
| Source | BU Alzheimer's Disease Research Center [V] | BRAINcode: Banner Sun Health, MGH/Mass ADRC, Harvard BTRC (McLean), U. Kentucky ADC, U. Maryland, PANDA (U. Washington), New Zealand brain bank [R] | Commercial biobank (PrecisionMed), living participants [R] |
| Library | **KAPA RNA HyperPrep with RiboErase** (rRNA depletion, stranded, random priming), NovaSeq 6000, PE ~2×101 [V] | Ovation RNA-seq V2 linear amplification of 7–8 ng total RNA → TruSeq RNA v2; HiSeq 2500, PE 2×75 [V/R] | Ribo-Zero rRNA removal → NEBNext Ultra Directional; PE 2×150 [V] |
| circRNA pipeline | Trimmomatic 0.39 → STAR 2.7.10b → **CIRCexplorer3/CLEAR 1.0.1** [V] | Unmapped reads → **TopHat-fusion → CIRCexplorer2** (incl. `--low-confidence`); ≥ 2 unique BSJ reads overall; 11,039 RNase R-validated set [V/R] | HISAT2 → **find_circ + CIRI2** [V] |
| Unit | **FPB** (fragments per billion mapped bases); integer BSJ counts recoverable exactly [V] | **RPM at the back-splice site** (normalized; denominator not stated) [V] | **"TPM" = reads × 10⁶ / total circRNA reads in the sample** (a composition normalization) [V] |
| Assembly | GRCh38 [V] | GEO says hg38, but **the matrix IDs are hg19** (95.4% both-end exon matches to hg19 RefSeq vs 0.5% to hg38; see GSE218203_preprocessing_report.md) [V] | GRCh38, Ensembl 82 [V] (*not* hg19; see §3) |
| Feature annotation | `chr:start-end:strand:transcript`; host transcript Ensembl v108 or RefSeq [V] | `chr_start_end`; **no strand, no host gene** [V] | `circRNA` name (13,653 circBase `hsa_circ_…` + 35,790 `novel_circ_…`) **plus a `Chr:start-end` column** (`1:1223243-1223968`); **no strand** [V] |
| Features | 5,296 (pre-filtered by submitter) [V] | **13,401** rows in the downloaded matrix [V] (more than the paper's 11,039 RNase R-validated set, so "enriched" is not identical to that set) | 49,441 unique coordinates [V] |
| Usable circRNA measurement for every donor | 128 of 142 donors; 14 donors absent [V] | 83/83 TCPY columns present in the matrix [V] | **98/98**: one `_tpm` column per GSM; IDs match GSM `description` exactly; prefix (AD/C) matches GEO diagnosis 98/98 [V] |
| Age | GEO, censored "90+" [V] | Supp Data S1: AD median 82, HC 85 (p = 0.52) [V] | Paper Table S1 (per subject) [V]: AD median 72 vs controls 68 (p = 0.001) |
| Sex | GEO field **contradicts data for 34/142** [V] | Supp Data S1: AD 29 F / 14 M; HC 23 F / 17 M [V] | Table S1 [V]: AD 23 F / 26 M; controls 17 F / 31 M |
| Race / ethnicity | not provided | not extracted | Table S1 [V]: **AD 31 Hispanic / 12 Caucasian / 6 African American vs controls 2 / 43 / 3 (χ² p = 3 × 10⁻¹⁰)**. Severe ancestry confounding |
| PMI | **Not available** on GEO [V] | Supp Data S1: median 3 h both groups (p = 0.42) [V] | n/a (living) |
| Batch | 7 plates [V], uncertain if rows are offset | Batches 10/11, balanced (18/18, 25/22) [V] | Not given [V] |
| RNA quality | RQN [V] | **RIN lower in AD: 7.1 vs 7.8 (p = 0.009)** [V] | RIN ≥ 7 inclusion [R]; per-sample values not on GEO |
| Raw reads | SRA PRJNA1498080, public [V] | SRA PRJNA902741, TCPY 83/83 public [V] | SRA PRJNA1043721, public [V] |
| Publication | Puri et al. 2023 (parent cohort; doi:10.1002/alz.12960) | Dong et al. 2023, *Nat Commun*, doi:10.1038/s41467-023-40348-0 | Paz et al. 2026, *Alzheimers Res Ther*, doi:10.1186/s13195-026-01977-x |

### 1a. Why GSE218203 has 197 samples but 83 donors in the AD/HC comparison [V]
GSE218203 is a multi-cell-type atlas, not an AD study:
- **197 samples = 104 SNDA (dopamine neurons) + 83 TCPY (temporal-cortex pyramidal neurons) + 3 MCPY (motor-cortex Betz cells) + 4 PBMC + 3 fibroblasts.**
- The samples come from **186 unique subject IDs**: 179 brain donors plus 7 non-brain donors.
- 11 brain donors contributed **both** SNDA and TCPY samples; all 11 are healthy controls. No subject appears twice within a cell type, and no subject carries two diagnoses.
- **AD (n = 43) exists only in TCPY**, so the AD-vs-HC comparison is TCPY only: **83 samples = 83 donors**.
- The 11 shared HC donors only matter if SNDA samples are added. They must not be.
- The paper's "190 brain samples" equals 104 + 83 + 3 brain samples, not 190 brains.

### 1b. Does every GSE248417 donor have usable circRNA data and a verified label? [V]
- **circRNA values:** present for all 98 GEO samples. The workbook has exactly 98 `_tpm` columns, each equal to one GSM `description`, with none missing or extra. Column prefixes (`AD…`, `C…`) agree with the GSM `disease state` for 98/98.
- **Reconciliation with the paper's per-subject Table S1** (50 AD + 50 controls; MMSE, ADAS-Cog, age, sex, race):
  - **AD:** 49 of 50 are on GEO. **AD8655 is missing** from GEO.
  - **Controls:** 48 GEO controls match one Table S1 subject each. **GEO column `C8202_7603` matches two Table S1 controls (C8202 and C7603).** It is most likely a library from two people's combined RNA, or a mislabelled sample. Either way it is **not a single donor and should be excluded**, leaving **49 AD vs 48 controls**.
- **Diagnosis quality:** clinical only (NINCDS-ADRDA, MMSE < 25, ADAS-Cog > 13; controls MMSE ≥ 28 in Table S1), no amyloid/tau biomarkers [R]. Some "AD" may be other dementias.
- **Confounding (from Table S1):**
  - Race/ethnicity is almost completely separated by group (AD 63% Hispanic vs controls 90% Caucasian; p = 3 × 10⁻¹⁰).
  - AD participants are older (72 vs 68; p = 0.001).
  - Blood RNA differs by ancestry and age, so **any AD-vs-control blood circRNA difference is confounded with ancestry**. Ancestry can be adjusted for only partially, because the groups barely overlap.
- **Units:** values are composition-normalized "TPM". The workbook gives group-mean read counts, not per-sample counts, so per-sample counts would need re-processing from FASTQ.
- **Signal warning:** the authors' two qPCR-tested circRNAs **did not amplify** [R], so blood circRNA signals here may be near the detection limit.
- **GSE248422** is the small-RNA library of the **same 98 donors** [V] and holds no circRNA. It is never an independent cohort.

---

## 2. Donor overlap between the three datasets

| Pair | Evidence | Conclusion |
|---|---|---|
| GSE339279 ↔ GSE218203 | Different source banks: BU-ADRC vs seven BRAINcode banks, **BU-ADRC not among them** [R]. ID systems are unrelated (`1000`–`1223` vs `BN…`/`NZ-H…`/`ND…`) [V]. Different regions (hippocampus vs middle temporal gyrus) | **No evidence of shared donors.** Not provable at donor level with public IDs [I]. A brain could in principle reach two banks, but no shared bank is listed |
| GSE339279 ↔ GSE248417 | Post-mortem brain bank (Boston) vs living participants from a commercial blood biobank [R] | **No overlap expected** [I] |
| GSE218203 ↔ GSE248417 | Post-mortem brain banks vs living commercial-biobank participants [R] | **No overlap expected** [I] |
| GSE248417 ↔ GSE248422 | Same 98 donors, two library types [V] | **Same cohort**: never count as two |
| GSE339279 total ↔ poly(A)± libraries | Same 142 donors [V] | **Same cohort** |
| GSE339279 ↔ Puri et al. 2023 BU cohort | GSE339279 is a subset of the 207-donor parent cohort [R] | **Same cohort** |

**Definitive check (optional; needs raw reads):** call common SNPs from the RNA-seq reads of GSE339279 and GSE218203 and compare genotype identity (identity-by-state, IBS). This is the only way to *prove* no shared donors. It is not needed for a validation design that uses cohorts separately, but it should be done before any pooling.

---

## 3. circRNA identifier harmonization

### 3.1 What was tested [V]
- **GSE248417 vs GSE339279:** comparing all 49,441 GSE248417 coordinates with GSE339279's 5,296 `chrom/start/end` keys:

  | Offset applied to GSE339279 (start, end) | Exact matches |
  |---|---:|
  | (0, 0) | **3,343 / 5,296 (63%)** |
  | (+1, 0), (−1, 0), (0, +1), (0, −1), (+1, +1) | **0** |

  So GSE248417's `Chr:start-end` column is **GRCh38 using the same start convention as GSE339279**. That is the BED-style convention I verified for GSE339279 in Stage 4: the start is 0-based and the end is the exon end, with 5,158 features landing exactly on Ensembl exon boundaries. The circBase IDs in GSE248417 are labels only. **Do not lift over** GSE248417 coordinates: they are already GRCh38.
- **GSE339279 strand collisions:** no `chrom:start-end` key occurs on both strands. A strand-less key is unambiguous within this dataset.
- **GSE218203 (UPDATE after download):** the IDs are **hg19, 0-based start**, not hg38 [V]. A liftover to GRCh38 is required before matching. *Original note:* the build was recorded as hg38 and the **start convention not yet verified**: the two IDs visible in the header read are rare circRNAs that sit on no Ensembl v108 exon boundary under either convention, and they don't occur in GSE339279. CIRCexplorer2 (like CIRCexplorer3/CLEAR) writes BED-style 0-based starts, so the same convention is *expected* [I]. It must be tested on the full ID list after download.

### 3.2 Harmonization procedure (to run after download)
1. **One canonical key:** `chrom:start0-end:strand` on GRCh38 (0-based start, 1-based end). Normalize contig names (`1` → `chr1`, `MT` → `chrM`) and keep primary chromosomes only.
2. **Parse per dataset:**
   - GSE339279: from `chr:start-end:strand:transcript`. Keep the transcript only as an annotation column.
   - GSE218203: from `chr_start_end`. Strand missing.
   - GSE248417: from `Chr:start-end`. Strand missing. Keep circBase/novel names as aliases.
3. **Verify the start convention empirically, per dataset,** before matching. Count exact, +1 and −1 matches against GSE339279 *and* against Ensembl v108 exon starts/ends. Accept the offset only if one offset clearly dominates (as for GSE248417: 3,343 vs 0).
4. **Assign strand** where missing, by the host gene(s) whose exon boundaries coincide with both back-splice ends:
   - Both ends on exon boundaries of one gene → that gene's strand.
   - Genes on both strands qualify → **ambiguous; exclude from cross-dataset matching**.
   - No exon-boundary match (intronic, intergenic or `--low-confidence` circRNAs) → match on `chrom:start-end` only if that coordinate pair is unique in both datasets; otherwise exclude.
5. **Match rule:** exact equality of the full back-splice junction (chrom, start, end, strand). **No tolerance window, no host-gene matching, no circBase-name matching.** One gene can host dozens of circRNAs (up to 100 in GSE339279), and circBase IDs from different releases can map to different junctions.
6. **One-to-one check:** any key that maps to more than one feature in either dataset (e.g. GSE339279 multi-locus `_2` IDs, alternative-contig duplicates) is dropped from matching and listed.
7. **Report** per dataset pair: features matched, unmatched, ambiguous-strand and dropped, saved as a harmonization table (`circRNA_key`, dataset IDs, host gene, match status).
8. **Liftover is needed for GSE218203** (hg19; verified after download). GSE339279 and GSE248417 are GRCh38. Liftover (UCSC hg19→hg38 chain) would only be needed for hg19 resources such as circBase coordinates or array probes (GSE186929, GSE161435). Even then, a feature is accepted only if both ends lift over and the span is unchanged.

### 3.3 What matched coordinates do *not* make comparable [I]
- **Units differ:** FPB (per mapped bases), RPM (per reads), "TPM" (per total circRNA reads). They are not interchangeable and must never be concatenated. Compare **within-dataset effect sizes** (log2 fold change between AD and control) instead.
- **Detection differs:** each dataset applies its own detection filter (GSE339279 ≥ 26% of samples; GSE218203 ≥ 2 reads overall + RNase R validation; GSE248417 unfiltered at 49k). A circRNA absent from one dataset can mean "not detected", not "not expressed".

---

## 4. Implications for the study design
- **Discovery:** GSE339279 only, gated on resolving the label mapping.
- **Independent validation:** GSE218203 TCPY (83 independent donors; covariates complete in Supp Data S1; RIN must be adjusted for).
- **Separate exploratory arm:** GSE248417 (blood; clinical diagnosis; 49 AD / 48 single-donor controls; severe ancestry confounding). It tests a different hypothesis: does a brain-derived candidate also differ in blood? Ancestry/age adjustment is mandatory, and results stay exploratory.
- **Never combined as samples:** any two of the three, GSE248422 with GSE248417, and GSE339279's poly(A)± libraries with its total-RNA library.
- **Meta-analysis:** valid only for the **brain** cohorts, on per-circRNA log fold changes, with random effects and heterogeneity reported. Blood is reported alongside, not pooled.
