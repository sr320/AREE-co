# Sensitivity fits for one PRJNA1050756 arm outside the primary contrast (T2 25 v 20 C, or T1 30 v 20 C).
# usage: Rscript check_prjna1050756_arm_sensitivity.R RESULTS_DIR FIT TEST   e.g. ... deseq2_other_arms T2_both T25
# Reports: library correlation outliers (median VST correlation below median - 3 MAD), source x temperature
# interaction, a mapping-rate covariate, leave-one-out refits, and 30 label shuffles within source that keep
# about half of each source's labels (balanced against the truth).
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly = TRUE); R <- paste0(a[[1]], "/"); fit <- a[[2]]; test <- a[[3]]
d <- readRDS(sprintf("%s%s/%s_vs_T20_dds.rds", R, fit, test))
ctr <- c("condition", test, "T20")
full <- results(d, contrast=ctr, alpha=.05); sig <- which(full$padj < .05)
cat(sprintf("%s %s v T20: %d libraries, %d genes at FDR < 0.05 (%d up, %d down)\n", fit, test, ncol(d), length(sig),
  sum(full$log2FoldChange[sig] > 0), sum(full$log2FoldChange[sig] < 0)))
rep <- function(nm, r) cat(sprintf("%s\tsig=%d\tof_full_sig: same_dir=%.3f still_sig=%.3f\n", nm, sum(r$padj<.05,na.rm=TRUE),
  mean(sign(r$log2FoldChange[sig])==sign(full$log2FoldChange[sig]),na.rm=TRUE), mean(r$padj[sig]<.05,na.rm=TRUE)))

v <- assay(vst(d, blind=TRUE)); cm <- cor(v); diag(cm) <- NA; med <- apply(cm, 2, median, na.rm=TRUE)
cut <- median(med) - 3 * mad(med)
cat(sprintf("median VST correlation: min %.3f (%s), cut-off %.3f, outliers: %s\n", min(med), names(which.min(med)), cut,
  if (any(med < cut)) paste(names(med)[med < cut], collapse=",") else "none"))
# A strong treatment effect splits the libraries in two and the pooled rule then flags a whole group,
# so the rule is also applied within each temperature.
for (g in levels(d$condition)) { w <- d$condition == g; cg <- cor(v[, w]); diag(cg) <- NA
  mg <- apply(cg, 2, median, na.rm=TRUE); cg_cut <- median(mg) - 3 * mad(mg)
  cat(sprintf("  within %s: min %.3f (%s), cut-off %.3f, outliers: %s\n", g, min(mg), names(which.min(mg)), cg_cut,
    if (any(mg < cg_cut)) paste(names(mg)[mg < cg_cut], collapse=",") else "none")) }

x <- d; design(x) <- ~source*condition; x <- DESeq(x, quiet=TRUE)
i <- results(x, name=tail(resultsNames(x),1), alpha=.05); cat("source x temperature interaction sig", sum(i$padj<.05,na.rm=TRUE), "\n")
q <- read.delim(paste0(R, "salmon_qc_other_arms.tsv"))
mr <- q$mapping_rate_percent[match(colnames(d), q$sample)]
cat(sprintf("mapping rate: %.1f%% (%s) v %.1f%% (T20); r with %s label = %.2f\n", mean(mr[d$condition==test]), test,
  mean(mr[d$condition=="T20"]), test, cor(mr, as.numeric(d$condition==test))))
x <- d; x$map <- as.numeric(scale(mr)); design(x) <- ~source+map+condition; x <- DESeq(x, quiet=TRUE)
rep("mapping_rate_covariate", results(x, contrast=ctr, alpha=.05))
for (s in colnames(d)) { x <- DESeq(d[, colnames(d)!=s], quiet=TRUE); rep(paste0("without_",s), results(x, contrast=ctr, alpha=.05)) }
set.seed(1050756); n <- c()
for (k in 1:30) { x <- d; for (s in c("NS","PE")) { w <- which(d$source==s); lab <- d$condition[w]
    repeat { new <- sample(lab); if (abs(sum(new==lab) - length(w)/2) <= 1) break }; x$condition[w] <- new }
  x <- DESeq(x, quiet=TRUE); n <- c(n, sum(results(x, contrast=ctr, alpha=.05)$padj<.05, na.rm=TRUE)) }
cat("shuffles (30, balanced within source):", sort(n), "\n")
