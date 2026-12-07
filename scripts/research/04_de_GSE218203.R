# 04: differential expression AD vs HC in GSE218203 (83 TCPY donors).
#
# Method: limma on the log2-RPM scale with voom precision weights. voom needs the counts behind
# the log2 matrix; they are the exactly recovered integer back-splice counts, and the library size
# is the study's total mapped reads (the RPM denominator), so voom's log-CPM equals the cleaned
# log2-RPM file. RPM itself is never treated as counts; DESeq2 is not used.
# Testable set (approved earlier): >= 1 read in >= 10 AD and >= 10 HC samples (fixed per scenario
# from the full 83, same set in all scenarios).
# Covariates: Age, Sex, log2(PMI), RIN, Batch (VIF <= 1.4). Braak stage is NOT used: it separates
# AD (5-6) from HC (0-4) completely, so adjusting for it would remove the disease effect.
# Scenarios: main (83); no_Braak4_HC (79); plus_detection (83, + log2 detected circRNAs).
# Run from scripts/research: conda run -n circrna-r Rscript 04_de_GSE218203.R

suppressPackageStartupMessages({ library(limma); library(edgeR) })
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", args, value = TRUE))))
root <- normalizePath(file.path(here, "..", ".."))
clean <- file.path(root, "final_cleaned_datasets", "GSE218203")
out <- file.path(root, "final_research_results", "Biomarker_Discovery")

counts <- as.matrix(read.csv(file.path(clean, "additional", "GSE218203_backsplice_counts_cleaned.csv"),
                             row.names = 1, check.names = FALSE))
meta <- read.csv(file.path(clean, "GSE218203_sample_metadata.csv"), row.names = 1, check.names = FALSE,
                 colClasses = c(Batch = "character"))
stopifnot(identical(colnames(counts), rownames(meta)))
meta$Diagnosis <- factor(meta$Diagnosis, levels = c("HC", "AD"))
meta$Sex <- factor(meta$Sex)
meta$Batch <- factor(meta$Batch)
z <- function(x) as.numeric(scale(x))
meta$Age_z <- z(meta$Age)
meta$log2PMI_z <- z(log2(meta$PMI_hours))
meta$RIN_z <- z(meta$RIN)
meta$log2Detected_z <- z(log2(colSums(counts > 0)))

det <- counts > 0
testable <- rowSums(det[, meta$Diagnosis == "AD"]) >= 10 & rowSums(det[, meta$Diagnosis == "HC"]) >= 10
cat("testable circRNAs:", sum(testable), "\n")
base <- ~ Diagnosis + Age_z + Sex + log2PMI_z + RIN_z + Batch
scen <- list(
  main = list(f = base, keep = rep(TRUE, nrow(meta))),
  no_Braak4_HC = list(f = base, keep = !(meta$Diagnosis == "HC" & meta$Braak_Stage >= 4)),
  plus_detection = list(f = update(base, ~ . + log2Detected_z), keep = rep(TRUE, nrow(meta)))
)
info <- list()
for (s in names(scen)) {
  m <- meta[scen[[s]]$keep, ]
  y <- DGEList(counts[testable, rownames(m)], lib.size = m$Total_mapped_reads)
  design <- model.matrix(scen[[s]]$f, data = m)
  stopifnot(qr(design)$rank == ncol(design))
  fit <- eBayes(lmFit(voom(y, design), design))
  tt <- topTable(fit, coef = "DiagnosisAD", number = Inf, sort.by = "none", confint = TRUE)
  tt <- data.frame(Feature_ID = rownames(tt), Dataset = "GSE218203", Scenario = paste0("GSE218203_", s),
                   n_AD = sum(m$Diagnosis == "AD"), n_HC = sum(m$Diagnosis == "HC"), tt, check.names = FALSE)
  write.csv(tt, file.path(out, sprintf("DE_GSE218203_%s_raw.csv", s)), row.names = FALSE)
  info[[s]] <- data.frame(scenario = s, n = nrow(m), n_AD = sum(m$Diagnosis == "AD"), n_HC = sum(m$Diagnosis == "HC"),
                          tested = sum(testable), fdr05 = sum(tt$adj.P.Val < 0.05), fdr10 = sum(tt$adj.P.Val < 0.10),
                          p05 = sum(tt$P.Value < 0.05), df_prior = fit$df.prior)
}
info <- do.call(rbind, info)
print(info)
write.csv(info, file.path(out, "DE_GSE218203_model_info.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_GSE218203.txt"))
