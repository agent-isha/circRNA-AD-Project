# Step 9: AD vs HC differential expression with limma-voom (approved U2, U5-U7).
#
# limma-voom in one paragraph: counts are turned into log2-CPM; voom estimates how the
# variance of each observation depends on its mean (low counts are noisier) and gives every
# observation a precision weight. A weighted linear model is then fitted per circRNA, and
# empirical Bayes shrinks each circRNA's variance toward the common trend, which stabilises
# tests when there are few reads.
#
# Choices (approved):
#   * Input: exactly recovered integer back-splice counts, NOT RPM (U2).
#   * Library size: total mapped reads from the study (U2). No TMM: with 143 sparse circRNAs,
#     one of which holds ~half of the reads, TMM's "most features do not change" assumption
#     cannot be checked; the study's own depth is the safer scale.
#   * Batch as covariate, no ComBat (U5). RIN always in the model (U6).
#   * Testable set fixed in step 8 (U3); BH correction within those 143 circRNAs.
#
# Models:
#   P   primary      ~ Diagnosis + Age + Sex + log2 PMI + RIN + Batch            (83 samples)
#   S1  U6           P + log2(detected circRNAs)                                 (83)
#   S2  U7           P without the 3 PCA-flagged samples                        (80)
#   S3  U7           P without the 4 Braak-4 controls                           (79)
#
# Run: conda run -n circrna-r Rscript 09_limma_voom_de.R   (from scripts/GSE218203/)

suppressPackageStartupMessages({ library(limma); library(edgeR) })

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
inp <- file.path(root, "data", "intermediate", "GSE218203", "de_inputs")
out <- file.path(root, "results", "differential_expression", "GSE218203")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

counts <- as.matrix(read.csv(file.path(inp, "counts_testable.csv"), row.names = 1, check.names = FALSE))
samples <- read.csv(file.path(inp, "samples.csv"), row.names = 1, stringsAsFactors = FALSE)
stopifnot(identical(colnames(counts), rownames(samples)))
samples$Diagnosis <- factor(samples$Diagnosis, levels = c("HC", "AD"))
samples$Sex <- factor(samples$Sex)
samples$Batch <- factor(samples$Batch)

base_formula <- ~ Diagnosis + Age_z + Sex + log2PMI_z + RIN_z + Batch
models <- list(
  P  = list(formula = base_formula, keep = rep(TRUE, nrow(samples))),
  S1 = list(formula = update(base_formula, ~ . + log2Detected_z), keep = rep(TRUE, nrow(samples))),
  S2 = list(formula = base_formula, keep = samples$in_S2_no_PCA_flagged == "True"),
  S3 = list(formula = base_formula, keep = samples$in_S3_no_Braak4_HC == "True")
)

run_model <- function(name, spec) {
  s <- samples[spec$keep, , drop = FALSE]
  y <- DGEList(counts[, rownames(s)], lib.size = s$lib_size)  # norm.factors stay 1
  design <- model.matrix(spec$formula, data = s)
  stopifnot(qr(design)$rank == ncol(design))
  png(file.path(out, sprintf("voom_mean_variance_%s.png", name)), width = 900, height = 700, res = 120)
  v <- voom(y, design, plot = TRUE)
  dev.off()
  fit <- eBayes(lmFit(v, design))
  tt <- topTable(fit, coef = "DiagnosisAD", number = Inf, sort.by = "none", confint = TRUE)
  tt <- data.frame(circRNA = rownames(tt), model = name, n_samples = nrow(s),
                   n_AD = sum(s$Diagnosis == "AD"), n_HC = sum(s$Diagnosis == "HC"), tt, check.names = FALSE)
  write.csv(tt, file.path(out, sprintf("DE_%s.csv", name)), row.names = FALSE)
  write.csv(design, file.path(out, sprintf("design_%s.csv", name)))
  cat(sprintf("%s: n=%d (AD %d / HC %d), df.prior=%.2f, FDR<0.05: %d, FDR<0.10: %d, nominal p<0.05: %d\n",
              name, nrow(s), sum(s$Diagnosis == "AD"), sum(s$Diagnosis == "HC"), fit$df.prior,
              sum(tt$adj.P.Val < 0.05), sum(tt$adj.P.Val < 0.10), sum(tt$P.Value < 0.05)))
  data.frame(model = name, n = nrow(s), df_prior = fit$df.prior, s2_prior = fit$s2.prior)
}

info <- do.call(rbind, lapply(names(models), function(n) run_model(n, models[[n]])))
write.csv(info, file.path(out, "model_info.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
