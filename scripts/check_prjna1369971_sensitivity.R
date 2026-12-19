# Sensitivity fits for the PRJNA1369971 primary contrast (25 v 15 C, ~ block + condition):
# source x temperature and time x temperature interactions, mapping-rate covariate, leave-one-out,
# and label shuffles kept within each source x time point block.
# usage: Rscript scripts/check_prjna1369971_sensitivity.R ANALYSIS_ROOT/deseq2
suppressPackageStartupMessages(library(DESeq2))
R <- paste0(commandArgs(trailingOnly = TRUE)[[1]], "/")
d <- readRDS(paste0(R, "primary/T25_vs_T15_dds.rds"))
d$block <- factor(d$block); d$source <- factor(d$source); d$time <- factor(d$time)
contrast <- c("condition", "T25", "T15")
full <- results(d, contrast = contrast, alpha = .05); sig <- which(full$padj < .05)
cat("primary sig", length(sig), "\n")
rep <- function(nm, r) cat(sprintf("%s\tsig=%d\tof_primary_sig: same_dir=%.3f still_sig=%.3f\n", nm,
  sum(r$padj < .05, na.rm = TRUE), mean(sign(r$log2FoldChange[sig]) == sign(full$log2FoldChange[sig]), na.rm = TRUE),
  mean(r$padj[sig] < .05, na.rm = TRUE)))
for (f in c("source", "time")) {
  other <- setdiff(c("source", "time"), f)
  x <- d; design(x) <- as.formula(sprintf("~ %s + %s * condition", other, f)); x <- DESeq(x, quiet = TRUE)
  i <- results(x, name = tail(resultsNames(x), 1), alpha = .05)
  cat(sprintf("%s x temperature interaction sig %d\n", f, sum(i$padj < .05, na.rm = TRUE)))
}
q <- read.delim(paste0(R, "salmon_qc.tsv"))
x <- d; x$map <- as.numeric(scale(q$mapping_rate_percent[match(colnames(x), q$sample)]))
cat(sprintf("mapping rate v temperature: r = %.2f\n", cor(x$map, as.numeric(x$condition == "T25"))))
design(x) <- ~block + map + condition; x <- DESeq(x, quiet = TRUE)
rep("mapping_rate_covariate", results(x, contrast = contrast, alpha = .05))
for (s in colnames(d)) {
  x <- DESeq(d[, colnames(d) != s], quiet = TRUE)
  rep(paste0("without_", s), results(x, contrast = contrast, alpha = .05))
}
set.seed(1369971); n <- c()
for (k in 1:30) {
  x <- d
  for (b in levels(d$block)) {
    w <- which(d$block == b); lab <- d$condition[w]
    repeat { new <- sample(lab); if (sum(new == lab) %in% c(4, 6)) break }  # 2 or 3 of 5 keep their label
    x$condition[w] <- new
  }
  x <- DESeq(x, quiet = TRUE)
  n <- c(n, sum(results(x, contrast = contrast, alpha = .05)$padj < .05, na.rm = TRUE))
}
cat("shuffles (30, within block):", sort(n), "\n")
