#!/usr/bin/env Rscript
# Robustness of the PRJNA804582 stress contrasts. Refits the dds saved by run_prjna804582_salmon.sh for each
# tissue (~ injection + condition, 6 v 6) and writes one row per fit to fit_checks.tsv:
#   primary      the saved model
#   leave_out    each library left out in turn
#   sham, tcap   stress against control among oysters with one injection only (3 v 3)
#   injection    TCAP peptide against seawater, from the primary model
#   interaction  whether the stress response differs between injections
#   without_three_controls  hemocytes only: each of the 20 ways to leave out three of the six controls
#   flagged_vs_other_controls  hemocytes only: the controls that fail the outlier rule against the others
# Also writes library_checks.tsv beside it: outlier rule, read counts, genes detected, share of reads in the
# 100 most abundant genes, and counts per million from heart-enriched genes (a sign of heart tissue in hemocytes).
# Usage: check_prjna804582_fits.R ANALYSIS_ROOT OUTPUT_TSV [THREADS]
suppressMessages({library(DESeq2); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]; output <- args[2]; threads <- if (length(args) > 2) as.integer(args[3]) else 4L

refit <- function(saved, keep, formula) {
  data <- droplevels(as.data.frame(colData(saved))[keep, c("sample", "injection", "condition")])
  data$injection <- factor(data$injection); data$condition <- factor(data$condition, levels = c("control", "stress"))
  dds <- DESeqDataSetFromMatrix(counts(saved)[, keep], data, formula)
  assay(dds, "avgTxLength", withDimnames = FALSE) <- assay(saved, "avgTxLength")[, keep]
  suppressMessages(DESeq(dds, quiet = TRUE))
}

load <- function(tissue) readRDS(file.path(root, "deseq2", tissue, "stress_vs_control_dds.rds"))
cpm <- function(dds) t(t(counts(dds)) / colSums(counts(dds))) * 1e6
heart <- cpm(load("heart")); hemocyte <- cpm(load("hemocyte"))
shared <- intersect(rownames(heart), rownames(hemocyte))
# 50-fold higher in heart than in the median hemocyte library, and above 50 counts per million
markers <- shared[rowMeans(heart[shared, ]) > 50 & rowMeans(heart[shared, ]) > 50 * (apply(hemocyte[shared, ], 1, median) + 0.5)]
libraries <- do.call(rbind, lapply(c("heart", "hemocyte"), function(tissue) {
  saved <- load(tissue); n <- counts(saved)
  r <- as.matrix(read.csv(file.path(root, "deseq2", tissue, "sample_vst_correlations.csv"), row.names = 1, check.names = FALSE))
  r <- r[as.character(saved$sample), as.character(saved$sample)]; diag(r) <- NA
  m <- apply(r, 1, median, na.rm = TRUE); cutoff <- median(m) - 3 * mad(m)
  data.frame(tissue = tissue, sample = as.character(saved$sample), median_vst_correlation = round(m, 4), cutoff = round(cutoff, 4),
             fails_outlier_rule = m < cutoff, million_read_pairs_counted = round(colSums(n) / 1e6, 2), genes_with_10_reads = colSums(n >= 10),
             top_100_gene_share = round(apply(n, 2, function(x) sum(sort(x, decreasing = TRUE)[1:100]) / sum(x)), 3),
             heart_marker_cpm = round(colSums((if (tissue == "heart") heart else hemocyte)[markers, ])))
}))
write.table(libraries, file.path(dirname(output), "library_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(length(markers), "heart-enriched genes\n"); print(libraries, row.names = FALSE)

tables <- lapply(c("heart", "hemocyte"), function(tissue) {
  saved <- load(tissue)
  everyone <- rep(TRUE, ncol(saved)); injection <- as.character(saved$injection)
  stress <- function(dds) results(dds, contrast = c("condition", "stress", "control"), alpha = 0.05)
  fitted <- refit(saved, everyone, ~injection + condition)
  primary <- stress(fitted); genes <- rownames(primary)[which(primary$padj < 0.05)]
  stopifnot(length(genes) == sum(results(saved, alpha = 0.05)$padj < 0.05, na.rm = TRUE))
  row <- function(check, detail, x, compare = TRUE) {
    hits <- which(x$padj < 0.05)
    data.frame(tissue = tissue, check = check, detail = detail, significant = length(hits), higher = sum(x$log2FoldChange[hits] > 0),
               primary_genes_significant = if (compare) length(intersect(genes, rownames(x)[hits])) else NA,
               primary_genes_same_direction = if (compare) sum(sign(x[genes, "log2FoldChange"]) == sign(primary[genes, "log2FoldChange"]), na.rm = TRUE) else NA)
  }
  crossed <- refit(saved, everyone, ~injection * condition)
  rows <- c(list(row("primary", "all", primary)),
    mclapply(seq_along(everyone), function(i) row("leave_out", as.character(saved$sample)[i],
      stress(refit(saved, seq_along(everyone) != i, ~injection + condition))), mc.cores = threads),
    lapply(c("sham", "tcap"), function(level) row(level, "3 v 3", stress(refit(saved, injection == level, ~condition)))),
    list(row("injection", "tcap_vs_sham", results(fitted, contrast = c("injection", "tcap", "sham"), alpha = 0.05), FALSE),
         row("interaction", "injection:condition", results(crossed, name = tail(resultsNames(crossed), 1), alpha = 0.05), FALSE)))
  if (tissue == "hemocyte") {
    names <- as.character(saved$sample); control <- names[saved$condition == "control"]
    flagged <- libraries$sample[libraries$tissue == tissue & libraries$fails_outlier_rule]
    stopifnot(length(flagged) == 3, flagged %in% control)
    rows <- c(rows, mclapply(combn(control, 3, simplify = FALSE), function(out) row("without_three_controls", paste(out, collapse = ","),
      stress(refit(saved, !names %in% out, ~injection + condition))), mc.cores = threads))
    split <- saved; split$condition <- factor(ifelse(names %in% flagged, "stress", "control"), levels = c("control", "stress"))
    rows <- c(rows, list(row("flagged_vs_other_controls", "3 v 3", stress(refit(split, names %in% control, ~injection + condition)))))
  }
  do.call(rbind, rows)
})
table <- do.call(rbind, tables)
write.table(table, output, sep = "\t", quote = FALSE, row.names = FALSE)
print(table, row.names = FALSE)
