#!/usr/bin/env Rscript
# Is the PRJNA281433 PAH contrast distinguishable from chance? Refits the primary model (6 control v 5 PAH
# oysters, genes with >= 10 reads in >= 3 oysters, the filter of run_salmon_tximport_deseq2.R) with:
#   shuffled    60 of the 350 labelings that call 2 or 3 of the 5 PAH oysters "PAH" (with 3 or 2 controls)
#   leave_out   each oyster left out in turn
#   min_oysters the count filter asked of more oysters
# Writes label_check.tsv (one row per fit) and significant_genes.tsv (normalized counts per oyster).
# Usage: check_prjna281433_labels.R ANALYSIS_ROOT OUTPUT_DIR [THREADS]
suppressMessages({library(tximport); library(DESeq2); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]; out <- args[2]; threads <- if (length(args) > 2) as.integer(args[3]) else 4L

design <- read.csv(file.path(root, "deseq2_samplesheet.csv"))
labels <- design$condition
tx2gene <- read.delim(file.path(root, "tx2gene_no_rrna.tsv"))
txi <- suppressMessages(tximport(setNames(file.path(root, "salmon", design$sample, "quant.sf"), design$sample),
                                 type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE))

fit <- function(keep, condition, min_oysters = 3) {
  part <- list(abundance = txi$abundance[, keep], counts = txi$counts[, keep], length = txi$length[, keep],
               countsFromAbundance = "no")
  data <- design[keep, ]
  data$condition <- factor(condition, levels = c("control", "pah"))
  dds <- suppressMessages(DESeqDataSetFromTximport(part, data, ~condition))
  dds <- dds[rowSums(counts(dds) >= 10) >= min_oysters, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  list(result = results(dds, contrast = c("condition", "pah", "control"), alpha = 0.05),
       counts = counts(dds, normalized = TRUE))
}
significant <- function(x) rownames(x$result)[which(x$result$padj < 0.05)]

everyone <- seq_along(labels)
primary <- fit(everyone, labels)
genes <- significant(primary)
row <- function(check, detail, x) {
  shared <- intersect(genes, rownames(x$result))
  same <- sign(x$result[shared, "log2FoldChange"]) == sign(primary$result[shared, "log2FoldChange"])
  data.frame(check = check, detail = detail, tested_genes = sum(!is.na(x$result$pvalue)),
             significant = length(significant(x)), primary_genes_significant = length(intersect(genes, significant(x))),
             primary_genes_tested = length(shared), primary_genes_same_direction = sum(same))
}

controls <- which(labels == "control"); exposed <- which(labels == "pah")
shuffles <- list()
for (n_exposed in 2:3) {
  a <- combn(controls, length(exposed) - n_exposed); b <- combn(exposed, n_exposed)
  for (i in seq_len(ncol(a))) for (j in seq_len(ncol(b))) shuffles[[length(shuffles) + 1]] <- c(a[, i], b[, j])
}
set.seed(281)
shuffles <- shuffles[sample(length(shuffles), 60)]

rows <- c(
  list(row("primary", "true_labels", primary)),
  lapply(c(5, 8, 11), function(n) row("min_oysters", n, fit(everyone, labels, n))),
  mclapply(everyone, function(i) row("leave_out", design$sample[i], fit(everyone[-i], labels[-i])), mc.cores = threads),
  mclapply(shuffles, function(called) {
    shuffled <- rep("control", length(labels)); shuffled[called] <- "pah"
    row("shuffled", paste(sort(design$replicate[called]), collapse = "+"), fit(everyone, shuffled))
  }, mc.cores = threads))
table <- do.call(rbind, rows)
write.table(table, file.path(out, "label_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

genes <- genes[order(primary$result[genes, "padj"])]
counts <- round(primary$counts[genes, ], 1)
colnames(counts) <- design$replicate
write.table(data.frame(gene = genes, log2_fold_change = round(primary$result[genes, "log2FoldChange"], 2),
                       adjusted_p_value = signif(primary$result[genes, "padj"], 3),
                       oysters_with_10_reads = rowSums(primary$counts[genes, ] >= 10), counts, check.names = FALSE),
            file.path(out, "significant_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
shuffled <- table$significant[table$check == "shuffled"]
cat(length(genes), "genes with the true labels; shuffled median", median(shuffled), "and", sum(shuffled >= length(genes)),
    "of", length(shuffled), "at least as many\n")
