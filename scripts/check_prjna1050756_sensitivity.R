# Sensitivity fits for the T1 25 v 20 C contrast: source interaction, mapping-rate covariate, leave-one-out, label shuffles.
suppressPackageStartupMessages(library(DESeq2))
R <- paste0(commandArgs(trailingOnly = TRUE)[[1]], "/")  # ANALYSIS_ROOT/deseq2
d <- readRDS(paste0(R, "T1_both/T25_vs_T20_dds.rds"))
full <- results(d, contrast=c("condition","T25","T20"), alpha=.05); sig <- which(full$padj < .05)
rep <- function(nm, r) cat(sprintf("%s\tsig=%d\tof_full_sig: same_dir=%.3f still_sig=%.3f\n", nm, sum(r$padj<.05,na.rm=TRUE),
  mean(sign(r$log2FoldChange[sig])==sign(full$log2FoldChange[sig]),na.rm=TRUE), mean(r$padj[sig]<.05,na.rm=TRUE)))
x <- d; design(x) <- ~source*condition; x <- DESeq(x, quiet=TRUE)
i <- results(x, name=tail(resultsNames(x),1), alpha=.05); cat("interaction sig", sum(i$padj<.05,na.rm=TRUE), "\n")
q <- read.delim(paste0(R,"salmon_qc_T1.tsv")); x <- d; x$map <- as.numeric(scale(q$mapping_rate_percent[match(colnames(x), q$sample)]))
design(x) <- ~source+map+condition; x <- DESeq(x, quiet=TRUE); rep("mapping_rate_covariate", results(x, contrast=c("condition","T25","T20"), alpha=.05))
for (s in colnames(d)) { x <- DESeq(d[, colnames(d)!=s], quiet=TRUE); rep(paste0("without_",s), results(x, contrast=c("condition","T25","T20"), alpha=.05)) }
set.seed(1); n <- c()
for (k in 1:30) { x <- d; for (s in c("NS","PE")) { w <- which(d$source==s); lab <- d$condition[w]
    repeat { new <- sample(lab); if (sum(new==lab)==6) break }; x$condition[w] <- new }   # balanced against the true labels
  x <- DESeq(x, quiet=TRUE); n <- c(n, sum(results(x, contrast=c("condition","T25","T20"), alpha=.05)$padj<.05, na.rm=TRUE)) }
cat("shuffles (30, balanced within source):", sort(n), "\n")
