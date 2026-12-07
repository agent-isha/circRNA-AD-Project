# Data dictionary

Expression files are **circRNAs (rows) × samples (columns)**; the first column is the circRNA ID. Booleans are `True`/`False`. Empty cells mean "not applicable"; "unknown" means the value could not be determined (never guessed).

## GSE339279

**`GSE339279_expression_original_labels.csv` / `_proposed_corrected_labels.csv`**: `circRNA_id` + one column per library (`Sample_ID`); values = FPB as published.
`additional/GSE339279_backsplice_counts_*.csv`: exact integer back-splice reads. `additional/GSE339279_expression_log2_FPB_*.csv`: log2((count + 0.5) × FPB_per_read).

**`GSE339279_metadata_original_labels.csv` / `_proposed_corrected_labels.csv`** (128 rows, one per library):

| Column | Meaning |
|---|---|
| Sample_ID | Library number (= matrix column name) |
| Donor_ID | Donor (library number; one donor per library in this matrix) |
| GSM_of_data | GEO sample whose data this column is |
| SRA_run | SRA/ENA run of that library |
| Label_version | A: original GEO / B: proposed corrected (inferred) |
| Metadata_source_GSM | GSM whose characteristics are used (B: shifted source; empty if unassigned) |
| Label_status | A: as published; B: unchanged (segment 1) / corrected (shift +1 or +2) / unassigned (break point) |
| Diagnosis_detailed | AD, AD_VaD, AD_LBD, Control, Other, NA; empty if unassigned |
| Diagnosis_group | AD (all AD subtypes), Control, Other, Missing, Unassigned |
| Included_in_AD_vs_Control | True = column of this version's expression matrix |
| Exclusion_reason | Why the library is outside the cohort |
| Age / Age_90plus / Age_numeric_capped | Age as on GEO ("90+" censored) / censoring flag / numeric age with 90+ → 90 |
| Sex, RQN, Batch | Recorded sex, RNA quality number, sequencing plate (from the version's source GSM) |
| Sex_from_raw_reads | Sex called from XIST / chrY reads in the library's own SRA run |
| Sex_matches_raw_reads | Recorded sex equals raw-read sex (empty if unassigned) |
| FPB_per_read | FPB value of one read in this library (= 1 / billions of mapped bases) |
| Mapped_bases_billions_implied | Sequencing depth implied by FPB |
| Total_BSJ_reads | Back-splice reads in the library (all 5,296 circRNAs) |
| Detected_circRNAs_all_5296 | circRNAs with ≥ 1 read (all 5,296) |

**`GSE339279_circRNA_annotations.csv`** (5,296 rows): `Original_ID`; `Chromosome`, `Start` (0-based), `End`; `Strand` and `Strand_source`; `Genome_Assembly` (GRCh38); `Coordinate_Convention`; `Span_bp`; `Host_Transcript`, `Host_Transcript_Source` (Ensembl/RefSeq); `Host_Gene_Symbol`, `Host_Gene_ID` (Ensembl; "unknown" for RefSeq-only or unfound), `Host_Gene_Biotype`; `Annotation_Match` (Ensembl exact / other version / RefSeq / not found); `Both_ends_on_exon_boundaries`; `Strand_matches_host`; `Within_host_transcript`; `Flags` (alt_contig, chrY, multi_locus_transcript_suffix, duplicate_coordinates, host_transcript_not_found, host_gene_without_symbol, strand_differs_from_host, outside_host_transcript, not_both_ends_on_exon_boundaries); `Retained_version_A/B`, `Removal_reason_version_A/B`.

**`GSE339279_sample_QC.csv`** (128 rows): `Total_BSJ_reads`, `Mapped_bases_billions_implied`, `Detected_circRNAs` and `Zero_fraction` (5,233 retained circRNAs), `Median_nonzero_FPB`, `Max_FPB`, `Top_circRNA_share_of_reads`, `Median_Spearman_to_others`, `PC1–PC3` (log2 values of circRNAs detected in ≥ 50% of libraries), `robust_z_*` flags (|robust z| > 3.5), `QC_flag`, `QC_action` (all retained), group and cohort membership for both versions.

**`GSE339279_feature_QC.csv`** (5,296 rows): detection fraction (all 128, cohort A, cohort B), `Total_reads_all128`, mean/median/max FPB, `Max_single_sample_share`, `Flags` (alt_contig, chrY, multi_locus_transcript_suffix, single_sample_dominates ≥ 0.9, extreme_max_FPB), `Approved_Stage4_exclusion`, `Retained_version_A/B`, `Removal_reason_version_A/B`.

**`GSE339279_excluded_samples.csv`**: `Sample_ID`, `GSM_of_data`, `Diagnosis_detailed`, `Diagnosis_group`, `Exclusion_reason`, `Label_version`.

## GSE218203

**`GSE218203_expression_cleaned_RPM.csv`**: `Original_ID` (hg19, `chr_start_end`, 0-based start) + 83 TCPY sample columns; RPM as published.
**`GSE218203_expression_log2_RPM.csv`**: log2((count + 0.5) / (Total_mapped_reads + 1) × 1e6), same shape.
`additional/GSE218203_backsplice_counts_cleaned.csv`: exact integer counts; `additional/GSE218203_expression_original_RPM_all197.csv`: published matrix as CSV.

**`GSE218203_sample_metadata.csv`** (83 rows): `Sample_ID`, `GSM`, `Donor_ID`, `BRAINcode_subject_ID`, `Cell_Type` (TCPY), `Diagnosis` (AD/HC), `Age`, `Sex`, `PMI_hours`, `RIN`, `Braak_Stage`, `Lewy_Body_Stage_ULBSS` (empty = not given), `Batch`, `Replicate`, `BRAINcode_version`, depth fields (`Total_sequenced_reads`, `Total_mapped_reads` = RPM denominator, `Unique_mappers`, `Mappability`, `Pct_uniquely_mapped`, `Pct_back_spliced_reads`), `Donor_also_has_other_cell_types`, `Included`, `Exclusion_Reason`.

**`GSE218203_circRNA_annotations.csv`** (13,401 rows): `Original_ID`; `Chromosome_hg19`, `Start_hg19` (0-based), `End_hg19`; `Strand` (+/−/unknown; only when both ends sit on exon boundaries of the same gene); `Genome_Assembly`; `Host_Gene_hg19_RefSeq`; `Annotation_Status`; `Annotation_Source`; `Overlapping_Genes`; `Span_bp`; `Flags` (one_to_many_genes, overlapping_genes_on_both_strands, chrY_PAR/nonPAR, host_gene_unknown, no_hg38_ID, ...); `Coordinate_Convention`; `Retained_in_cleaned_matrix`, `Removal_reason`; liftover: `Liftover_Status`, `Liftover_Note`, `hg38_ID_Rule` (U1 exact / P1), `hg38_ID` (`chr:start-end`, 0-based start), `hg38_Chromosome/Start/End`, `hg38_Host_Gene_Ensembl`, `hg38_Host_Gene_RefSeq`.

**`GSE218203_sample_QC.csv`** (83 rows): depth, `Total_RPM`, `Total_BSJ_reads`, `Detected_circRNAs`, `Zero_fraction`, `Median_nonzero_RPM`, `Median_Spearman_to_others`, `robust_z_*`, `QC_flag`, `QC_flag_action`, `PC1–PC3`, chrY non-PAR reads (sex check).

**`GSE218203_feature_QC.csv`** (13,401 rows): detection (all, AD, HC), reads, RPM summaries, `max_sample_share_of_reads`, `flag_*` columns, annotation summary, `Retained_in_cleaned_matrix`, `Removal_reason`.

**`GSE218203_excluded_samples.csv`**: `Sample_ID`, `GSM`, `Donor_ID`, `Cell_Type`, `Diagnosis`, `Exclusion_Reason`.

## Both datasets
**`<dataset>_cleaning_log.csv`**: `Object_ID` (sample, circRNA or matrix), `Dataset`, `Operation`, `Reason`, `Original_Value`, `Final_Value`.
**`Reports/dataset_inventory.csv`**: every input file with size, open check, SHA-256, and comparison with the recorded checksum.
**`MANIFEST.csv`**: every output file with purpose, dimensions, bytes, SHA-256.
