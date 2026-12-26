# Sensitivity checks for one M. galloprovincialis toxicant fit from run_mgal_toxicant_deseq2.sh.
# usage: Rscript check_mgal_toxicant_sensitivity.R FIT_DIR TEST REFERENCE SALMON_QC_TSV [SHUFFLES]
# Reports: library correlation outliers (median VST correlation below median - 3 MAD, over all libraries and
# within each group), mapping rate against the treatment label and a refit with it as a covariate, a refit
# without the covariates of the primary design (sex for PRJNA561723), leave-one-out refits, and label shuffles
# that keep the design's covariates (balanced: each shuffle swaps about half of each group).
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly = TRUE)
fit_dir <- a[[1]]; test <- a[[2]]; ref <- a[[3]]; qc_path <- a[[4]]
shuffles <- if (length(a) >= 5) as.integer(a[[5]]) else 20
d <- readRDS(file.path(fit_dir, sprintf("%s_vs_%s_dds.rds", test, ref)))
ctr <- c("condition", test, ref)
sig_of <- function(x) { r <- results(x, contrast = ctr, alpha = .05); r$padj[is.na(r$padj)] <- 1; r }
full <- sig_of(d); sig <- full$padj < .05
cat(sprintf("%s v %s: %d libraries (%s), design %s, %d genes at FDR < 0.05 (%d up, %d down)\n", test, ref, ncol(d),
  paste(table(d$condition)[c(test, ref)], collapse = " v "), paste(deparse(design(d)), collapse = ""), sum(sig),
  sum(sig & full$log2FoldChange > 0), sum(sig & full$log2FoldChange < 0)))
agree <- function(r) { s <- r$padj < .05
  sprintf("%d genes, %.1f%% of the primary significant genes stay significant, %.1f%% keep their direction",
    sum(s), 100 * mean(s[sig]), 100 * mean(sign(r$log2FoldChange[sig]) == sign(full$log2FoldChange[sig]))) }

v <- assay(vst(d, blind = TRUE)); cm <- cor(v); diag(cm) <- NA; med <- apply(cm, 2, median, na.rm = TRUE)
cut <- median(med) - 3 * mad(med)
cat(sprintf("median VST correlation: min %.3f (%s), cut-off %.3f, outliers: %s\n", min(med), names(which.min(med)), cut,
  if (any(med < cut)) paste(names(med)[med < cut], collapse = ",") else "none"))
for (g in c(test, ref)) { w <- d$condition == g; cg <- cor(v[, w]); diag(cg) <- NA
  mg <- apply(cg, 2, median, na.rm = TRUE); cg_cut <- median(mg) - 3 * mad(mg)
  cat(sprintf("  within %s: min %.3f (%s), cut-off %.3f, outliers: %s\n", g, min(mg), names(which.min(mg)), cg_cut,
    if (any(mg < cg_cut)) paste(names(mg)[mg < cg_cut], collapse = ",") else "none")) }

q <- read.delim(qc_path)
mr <- q$mapping_rate_percent[match(colnames(d), q$sample)]
cat(sprintf("mapping rate: %.1f-%.1f%%, mean %.1f%% (%s) v %.1f%% (%s); r with the %s label = %.2f\n", min(mr), max(mr),
  mean(mr[d$condition == test]), test, mean(mr[d$condition == ref]), ref, test, cor(mr, as.numeric(d$condition == test))))
x <- d; x$mapping_rate <- as.numeric(scale(mr))
design(x) <- update(design(d), ~ mapping_rate + .); x <- DESeq(x, quiet = TRUE)
cat("with mapping rate as a covariate:", agree(sig_of(x)), "\n")
covariates <- setdiff(all.vars(design(d)), "condition")
if (length(covariates) > 0) {
  x <- d; design(x) <- ~condition; x <- DESeq(x, quiet = TRUE)
  cat(sprintf("without %s:", paste(covariates, collapse = "+")), agree(sig_of(x)), "\n")
}

loo <- sapply(colnames(d), function(s) { x <- d[, colnames(d) != s]; x$condition <- droplevels(x$condition)
  x <- DESeq(x, quiet = TRUE); r <- sig_of(x); s2 <- r$padj < .05
  c(sum(s2), mean(sign(r$log2FoldChange[sig & s2]) == sign(full$log2FoldChange[sig & s2]))) })
cat(sprintf("leave-one-out: %d-%d genes (fewest without %s); of genes significant in both, %.2f%% keep their direction\n",
  min(loo[1, ]), max(loo[1, ]), colnames(loo)[which.min(loo[1, ])], 100 * min(loo[2, ], na.rm = TRUE)))

set.seed(1)
groups <- split(seq_len(ncol(d)), d$condition)
shuffled <- replicate(shuffles, {
  lab <- as.character(d$condition)
  a_idx <- sample(groups[[test]], floor(length(groups[[test]]) / 2))
  b_idx <- sample(groups[[ref]], length(a_idx))
  lab[a_idx] <- ref; lab[b_idx] <- test
  x <- d; x$condition <- factor(lab, levels = levels(d$condition)); x <- DESeq(x, quiet = TRUE)
  sum(sig_of(x)$padj < .05) })
cat(sprintf("%d balanced label shuffles: %d-%d genes (median %d) against %d with the true labels\n", shuffles,
  min(shuffled), max(shuffled), as.integer(median(shuffled)), sum(sig)))
