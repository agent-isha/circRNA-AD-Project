# Raw data manifest: GSE218203

Source: NCBI GEO, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218203 (BioProject PRJNA902741)
Paper: Dong et al. 2023, Nat Commun, doi:10.1038/s41467-023-40348-0
Downloaded: 2026-11-19. Files are read-only and must never be edited.

| File | Original link | SHA-256 | Bytes |
|---|---|---|---|
| GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218203/suppl/GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz | 542392d9590397a09e78b8ad7cf47b7c9eea96b73d85afca3ac81e97ccdc61dc | 685955 |
| GSE218203_series_matrix.txt.gz | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218203/matrix/GSE218203_series_matrix.txt.gz | db7e04a0a0e784baf745a9589fe9a74cdebfc8084ec404a17d3a00c649732387 | 12959 |
| 41467_2023_40348_MOESM4_ESM.xlsx (Supplementary Data 1–7) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-40348-0/MediaObjects/41467_2023_40348_MOESM4_ESM.xlsx | 82afcffd64f743e98cb37d0820667978520c304d1f920e5409757b553d781809 | 3181718 |

Integrity: GEO and Springer publish no checksums for these files. Checks run instead: gzip -t passed (both .gz); the xlsx zip test passed; the matrix parsed cleanly (13,401 rows × 197 sample columns, no ragged rows, no negative values, no duplicate IDs; all IDs `chr_start_end`); the series matrix lists 197 GSMs.

Notes:
- The series matrix download returned HTTP 403 once and succeeded on retry.
- Use only the 83 `*_TCPY_*` columns (43 AD, 40 HC) for AD-vs-control work. The other 114 columns are other cell types.
- Per-sample covariates are in sheet "S1. RNA sequencing summary", keyed by `SOURCE_SAMPLE_ID` (= matrix column names).
