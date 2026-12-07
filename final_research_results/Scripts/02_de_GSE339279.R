# 02: differential expression AD vs Control in GSE339279, label versions A and B analysed separately.
#
# Method: limma-voom on the exactly recovered back-splice counts (the cleaned log2-FPB matrix is
# log2((count + 0.5) x FPB_per_read), i.e. the same data). Library size = mapped bases implied by
# FPB, so the scale is FPB's own. No TMM, no DESeq2 (FPB itself is never treated as counts).
# Filter: edgeR filterByExpr with the diagnosis groups (standard independent filter).
# Covariates: only 11-14 controls, so the primary model is kept small:
#   primary  ~ Diagnosis + Age + Sex + RQN        (age and RQN differ between groups)
#   batch    primary + Batch (7 plates)           (sensitivity)
# BH correction within each analysis. Age "90+" is used as 90 (censored).
# Run from scripts/research: conda run -n circrna-r Rscript 02_de_GSE339279.R

suppressPackageStartupMessages({ library(limma); library(edgeR) })
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", args, value = TRUE))))
root <- normalizePath(file.path(here, "..", ".."))
clean <- file.path(root, "final_cleaned_datasets", "GSE339279")
out <- file.path(root, "final_research_results", "Biomarker_Discovery")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

tags <- c(A = "original_labels", B = "proposed_corrected_labels")
info <- list()
for (v in names(tags)) {
  counts <- as.matrix(read.csv(file.path(clean, "additional", sprintf("GSE339279_backsplice_counts_%s.csv", tags[v])),
                               row.names = 1, check.names = FALSE))
  meta <- read.csv(file.path(clean, sprintf("GSE339279_metadata_%s.csv", tags[v])), row.names = 1,
                   colClasses = c(Sample_ID = "character"), na.strings = character(0), check.names = FALSE)
  meta <- meta[meta$Included_in_AD_vs_Control == "True", ]
  stopifnot(identical(colnames(counts), rownames(meta)))
  meta$Diagnosis <- factor(meta$Diagnosis_group, levels = c("Control", "AD"))
  meta$Age_z <- as.numeric(scale(as.numeric(meta$Age_numeric_capped)))
  meta$RQN_z <- as.numeric(scale(as.numeric(meta$RQN)))
  meta$Sex <- factor(meta$Sex)
  meta$Batch <- factor(meta$Batch)
  lib <- as.numeric(meta$Mapped_bases_billions_implied) * 1e9

  y <- DGEList(counts, lib.size = lib, group = meta$Diagnosis)
  keep <- filterByExpr(y, group = meta$Diagnosis)
  y <- y[keep, , keep.lib.sizes = TRUE]
  for (model in c("primary", "batch")) {
    f <- if (model == "primary") ~ Diagnosis + Age_z + Sex + RQN_z else ~ Diagnosis + Age_z + Sex + RQN_z + Batch
    design <- model.matrix(f, data = meta)
    stopifnot(qr(design)$rank == ncol(design))
    v_obj <- voom(y, design)
    fit <- eBayes(lmFit(v_obj, design))
    tt <- topTable(fit, coef = "DiagnosisAD", number = Inf, sort.by = "none", confint = TRUE)
    tt <- data.frame(Feature_ID = rownames(tt), Dataset = "GSE339279", Label_version = v,
                     Scenario = sprintf("GSE339279_%s_%s", v, model), n_AD = sum(meta$Diagnosis == "AD"),
                     n_Control = sum(meta$Diagnosis == "Control"), tt, check.names = FALSE)
    write.csv(tt, file.path(out, sprintf("DE_GSE339279_%s_%s_raw.csv", v, model)), row.names = FALSE)
    info[[length(info) + 1]] <- data.frame(scenario = sprintf("GSE339279_%s_%s", v, model), n = ncol(counts),
      n_AD = sum(meta$Diagnosis == "AD"), n_Control = sum(meta$Diagnosis == "Control"), tested = nrow(y),
      fdr05 = sum(tt$adj.P.Val < 0.05), fdr10 = sum(tt$adj.P.Val < 0.10), p05 = sum(tt$P.Value < 0.05),
      df_prior = fit$df.prior)
  }
}
info <- do.call(rbind, info)
print(info)
write.csv(info, file.path(out, "DE_GSE339279_model_info.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_GSE339279.txt"))
