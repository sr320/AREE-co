#!/usr/bin/env Rscript
# Pilot checks behind the blocked status of SGLO_OA_RNASEQ_PRJNA317523.
#
# Usage: Rscript scripts/check_prjna317523_pilot.R PILOT_DIR TX2GENE_NO_RRNA OUT_DIR
#
# PILOT_DIR holds, for spots 2,000,001-3,000,000 of each run (fastq-dump -N/-X --split-files):
#   design.tsv        run, name, condition (ambient or highCO2)
#   qc/RUN.json       fastp --detect_adapter_for_pe report
#   salmon/RUN/       salmon quant -l A --validateMappings --seqBias --gcBias on the
#                     GCF_032062105.1 transcripts with genome decoys
# TX2GENE_NO_RRNA is the GCF_032062105.1 transcript-to-gene table without rRNA genes.
suppressMessages({library(tximport); library(DESeq2)})
args <- commandArgs(TRUE)
pilot <- args[1]; out <- args[3]
design <- read.delim(file.path(pilot, "design.tsv"))
rownames(design) <- design$name
design$condition <- factor(design$condition, c("ambient", "highCO2"))
tx2gene <- read.delim(args[2])[, 1:2]

json_number <- function(text, key, after = "") {
  text <- sub(paste0(".*?", after), "", text, perl = TRUE)
  as.numeric(sub(paste0('.*?"', key, '"\\s*:\\s*([0-9.eE+-]+).*'), "\\1", text, perl = TRUE))
}
read_json <- function(path) paste(readLines(path, warn = FALSE), collapse = " ")

libraries <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  run <- design$run[i]
  meta <- read_json(file.path(pilot, "salmon", run, "aux_info", "meta_info.json"))
  fastp <- read_json(file.path(pilot, "qc", paste0(run, ".json")))
  quant <- read.delim(file.path(pilot, "salmon", run, "quant.sf"))
  pairs <- json_number(meta, "num_processed")
  in_table <- quant$Name %in% tx2gene[[1]]
  data.frame(run = run, library = design$name[i], condition = design$condition[i], read_pairs = pairs,
             percent_mapped = json_number(meta, "percent_mapped"),
             percent_rrna = 100 * sum(quant$NumReads[!in_table]) / pairs,
             percent_in_genes = 100 * sum(quant$NumReads[in_table]) / pairs,
             mean_fragment_length = json_number(meta, "frag_length_mean"),
             percent_gc = 100 * json_number(fastp, "gc_content", '"after_filtering"'),
             percent_duplicates = 100 * json_number(fastp, "rate", '"duplication"'))
}))

files <- setNames(file.path(pilot, "salmon", design$run, "quant.sf"), design$name)
txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE))
dds <- suppressMessages(DESeqDataSetFromTximport(txi, design, ~condition))
dds <- dds[rowSums(counts(dds) >= 5) >= 4, ]
correlation <- cor(assay(vst(dds, blind = TRUE)))
diag(correlation) <- NA
libraries$median_correlation <- apply(correlation, 1, median, na.rm = TRUE)
cutoff <- median(libraries$median_correlation) - 3 * mad(libraries$median_correlation)
libraries$below_outlier_cutoff <- libraries$median_correlation < cutoff
numeric <- sapply(libraries, is.numeric)
libraries[numeric] <- lapply(libraries[numeric], round, 3)
write.table(libraries, file.path(out, "library_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

contrast <- c("condition", "highCO2", "ambient")
fit <- function(object) suppressMessages(results(DESeq(object, quiet = TRUE), alpha = 0.05, contrast = contrast))
hits <- function(x) which(x$padj < 0.05)
rows <- list()
add <- function(check, x, note = "") rows[[length(rows) + 1]] <<- data.frame(
  check = check, significant = length(hits(x)), higher = sum(x$log2FoldChange[hits(x)] > 0),
  lower = sum(x$log2FoldChange[hits(x)] < 0), note = note)

primary <- fit(dds)
gene_length <- rowMeans(txi$length)[rownames(dds)]
up <- hits(primary)[primary$log2FoldChange[hits(primary)] > 0]
down <- setdiff(hits(primary), up)
add("primary", primary, sprintf("%d genes tested; median length %d bases (higher), %d (lower), %d (other)", nrow(dds),
    round(median(gene_length[up])), round(median(gene_length[down])), round(median(gene_length[-hits(primary)]))))

# Remove each library's smooth trend of expression on gene length.
factors <- normalizationFactors(estimateSizeFactors(dds))
logged <- log2(counts(dds) / factors + 1)
reference <- rowMeans(logged)
log_length <- log2(gene_length)
trend <- sapply(seq_len(ncol(dds)), function(i) {
  model <- loess((logged[, i] - reference) ~ log_length, subset = reference > 4, span = 0.5,
                 control = loess.control(surface = "direct"))
  predict(model, data.frame(log_length = log_length))
})
adjusted <- factors * 2^trend
corrected <- dds
normalizationFactors(corrected) <- adjusted / exp(rowMeans(log(adjusted)))
corrected <- fit(corrected)
add("gene_length_trend_removed", corrected,
    sprintf("%d also significant in the primary fit", length(intersect(hits(primary), hits(corrected)))))

covariate <- dds
covariate$rrna <- as.numeric(scale(libraries$percent_rrna))
design(covariate) <- ~rrna + condition
add("rrna_percent_as_covariate", fit(covariate),
    sprintf("correlation of rRNA percent with group %.2f", cor(libraries$percent_rrna, as.numeric(design$condition))))

splits <- combn(10, 5)
splits <- splits[, splits[1, ] == 1]
observed <- which(apply(splits, 2, function(k) all(design$condition[k] == "ambient")))
shuffled <- apply(splits[, -observed], 2, function(k) {
  object <- dds
  object$condition <- factor(ifelse(seq_len(10) %in% k, "ambient", "highCO2"), c("ambient", "highCO2"))
  length(hits(fit(object)))
})
fits <- do.call(rbind, rows)
fits <- rbind(fits, data.frame(check = "label_shuffles", significant = max(shuffled), higher = NA, lower = NA,
  note = sprintf("largest of all %d other 5 v 5 splits; median %g; %d reach the primary count",
                 length(shuffled), median(shuffled), sum(shuffled >= length(hits(primary))))))
write.table(fits, file.path(out, "fit_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("outlier cut-off %.3f\n", cutoff))
