#!/usr/bin/env Rscript
# PRJNA891447: does the 8 h V. bivalvicida response differ between resistant and susceptible
# families? Usage: prjna891447_class_by_infection.R ANALYSIS_ROOT TX2GENE OUTPUT_DIR
# Writes class_by_time_interaction.tsv (family-blocked model; the resistantXh8 coefficient is
# the extra 8 h log2 response in resistant families) and per_family_8h_log2fc.tsv (the 8 h
# response estimated in each family, to check that a class difference holds in all four).
suppressMessages({library(tximport); library(DESeq2)})
args <- commandArgs(TRUE)
root <- args[1]; tx2gene_path <- args[2]; out <- args[3]
s <- read.csv(file.path(root, "deseq2_samplesheet.csv"))
s$class <- factor(sub("_.*", "", s$condition), levels = c("susceptible", "resistant"))
s$time <- factor(paste0("h", s$timepoint_h), levels = c("h0", "h8"))
s$family <- factor(s$family)
rownames(s) <- s$sample
files <- setNames(file.path(root, "salmon", s$sample, "quant.sf"), s$sample)
tx <- read.delim(tx2gene_path)
txi <- tximport(files, type = "salmon", tx2gene = tx[, c("transcript_id", "gene_id")], dropInfReps = TRUE)
# Family absorbs class (nested); time and class:time vary within family.
dds <- DESeqDataSetFromTximport(txi, s, ~ family + time)
# Extra 8 h response in resistant families beyond the susceptible response (class x time).
mm <- cbind(model.matrix(~ family + time, s), resistantXh8 = as.numeric(s$class == "resistant" & s$time == "h8"))
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds, full = mm)
print(resultsNames(dds))
res <- results(dds, name = "resistantXh8")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.table(data.frame(gene_id = rownames(res), as.data.frame(res)), file.path(out, "class_by_time_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("tested", sum(!is.na(res$padj)), "interaction padj<0.05", sum(res$padj < 0.05, na.rm = TRUE),
    "stronger induction in resistant", sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE), "\n")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

# Per-family 8 h responses from ~ family + family:time.
pf <- DESeqDataSetFromTximport(txi, s, ~ family + family:time)
pf <- DESeq(pf[rowSums(counts(pf) >= 10) >= 3, ])
lfc <- sapply(levels(s$family), function(f) results(pf, name = paste0("family", f, ".timeh8"))$log2FoldChange)
rownames(lfc) <- rownames(pf)
write.table(data.frame(gene_id = rownames(lfc), lfc), file.path(out, "per_family_8h_log2fc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
