# Recommended download list

Only the files the agreed study design needs. All links were checked on 2026-11-19 (HTTP 200/206). **Nothing below has been downloaded into the project yet.**

## Already in the project (do not download again)
| File | Location |
|---|---|
| GSE339279 series matrix + total-RNA circRNA FPB matrix | `data/raw/GSE339279/` |
| GSE339279 total-RNA and poly(A)+ linear TPM, poly(A)− circRNA FPB (QC only) | `data/raw/GSE339279/` |
| Ensembl v108 GTF, UCSC ncbiRefSeq | `data/annotation/` |

## Step 1: validation cohort (small; download now once approved)
| # | File | What it is | Size | Direct link |
|---|---|---|---|---|
| 1 | `GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz` | circRNA RPM matrix, 197 samples (use the 83 TCPY columns only) | 670 KB | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218203/suppl/GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz |
| 2 | `GSE218203_series_matrix.txt.gz` | GEO sample metadata (diagnosis, cell type, batch, IDs) | 13 KB | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218203/matrix/GSE218203_series_matrix.txt.gz |
| 3 | `41467_2023_40348_MOESM4_ESM.xlsx` (Supplementary Data 1–7) | Sheet "S1": per-sample age, sex, PMI, RIN, Braak, batch, depth; keyed by `SOURCE_SAMPLE_ID` = matrix column names | 3.2 MB | https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-40348-0/MediaObjects/41467_2023_40348_MOESM4_ESM.xlsx |

## Step 2: blood exploratory arm (download when we reach that arm)
| # | File | What it is | Size | Direct link |
|---|---|---|---|---|
| 4 | `GSE248417_circRNA_ADvsControl_deg.xlsx` | DE stats + 98 per-sample circRNA TPM columns + `Chr:start-end` (GRCh38) | 34 MB | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE248nnn/GSE248417/suppl/GSE248417_circRNA_ADvsControl_deg.xlsx |
| 5 | `GSE248417_series_matrix.txt.gz` | GEO sample metadata (`description` = matrix column ID) | 9.6 KB | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE248nnn/GSE248417/matrix/GSE248417_series_matrix.txt.gz |
| 6 | `13195_2026_1977_MOESM1_ESM.docx` (Table S1) | Per-subject MMSE, ADAS-Cog, age, sex, race (AD IDs written `A####` = GEO `AD####`) | 30 KB | https://static-content.springer.com/esm/art%3A10.1186%2Fs13195-026-01977-x/MediaObjects/13195_2026_1977_MOESM1_ESM.docx |

## Step 0: GSE339279 label check (streamed reads, not full files)
Stream about 2 million read pairs for each of about 12–20 GSE339279 total-RNA runs on both sides of the suspected break points (libraries ~1033–1044 and ~1079–1085). Pick the run accessions from the SRA run table for [PRJNA1498080](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1498080). Count XIST and chrY-gene reads per GSM. About 1–2 GB in total. Needs `sra-tools` (`fasterq-dump`, a new dependency) and a small alignment or k-mer step. Approve the tool before I install anything.

## Not needed now (only if the design expands; each needs a separate decision)
| Dataset | Why it might be added | Cost |
|---|---|---|
| GSE278723 FASTQ (hippocampus) | Second hippocampus cohort; circRNAs must be called | ~1.3 TB; server/cloud |
| GSE313307 FASTQ (PFC) | Largest public cortex cohort with controls | ~572 GB; server/cloud |
| ENCODE RushAD total RNA-seq | DLPFC, 42 AD / 41 presumed controls | ~2 GB × 120; SE 101 |
| NIAGADS NG00059 (ACT), NG00083 (Knight), Synapse MSBB | Controlled-access cohorts | Data-access applications |

## Do not download
- **GSE248422:** small RNA, same donors as GSE248417, no circRNA.
- **GSE248423:** SuperSeries container with no files of its own.
- **GSE186929, GSE161435, GSE161199, GSE197505:** tiny or off-target. Revisit only for a specific question.
