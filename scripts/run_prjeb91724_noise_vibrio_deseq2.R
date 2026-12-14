usage <- paste(
  "usage: Rscript run_prjeb91724_noise_vibrio_deseq2.R QUANT_DIR DESIGN.csv TX2GENE.tsv OUTPUT_DIR",
  "[--experiments=e1] [--exclude=REPLICATE[+REPLICATE...]] [--min-samples=3]",
  "[--min-per-cell=2] [--cell-count=5] [--covariate=COLUMN]"
)
# PRJEB91724 (Chapuis et al. 2025): gill from Mytilus spp. kept 7 d with ship-noise playback or a silent
# speaker, then given a 24 h Vibrio splendidus or mock bath; one mussel per library. Experiment e1
# (E-MTAB-15323, the published 2 x 2) has 6 mussels per cell; e2 (E-MTAB-15321, a separate repeat run
# in another season) has 3 per cell.
#
# Model: ~ noise + vibrio + noise:vibrio, with "~ experiment +" in front when both experiments are fit.
# The cross-stress priming contrast is the interaction: the Vibrio response of noise-exposed mussels
# minus that of silent-tank mussels. Negative log2 fold changes are genes whose response to Vibrio is
# weaker (or reversed) after noise, the authors' "suppressed" direction.
#
# Each noise x Vibrio cell enters the interaction, so a gene must be measured in each cell of each
# fitted experiment: at least --min-per-cell libraries (fewer if a cell has fewer) with a normalized
# count >= --cell-count. This removes genes absent from a whole cell, such as Mytilus
# presence-absence genes, which otherwise get extreme log2 fold changes.
#
# --covariate names a numeric column of QUANT_DIR/salmon_qc_summary.tsv (such as mapping_rate_percent),
# centred and scaled, added at the front of the design as a sensitivity check.
args <- commandArgs(trailingOnly = TRUE)
is_option <- grepl("^--", args)
positional <- args[!is_option]
options <- list(experiments = "e1", exclude = "", min_samples = "3", min_per_cell = "2", cell_count = "5", covariate = "")
for (arg in args[is_option]) {
  parts <- regmatches(arg, regexec("^--([a-z-]+)=(.*)$", arg))[[1]]
  key <- if (length(parts) == 3) gsub("-", "_", parts[[2]]) else ""
  if (!key %in% names(options)) stop(paste("unknown or malformed option:", arg, "\n", usage))
  options[[key]] <- parts[[3]]
}
if (length(positional) != 4) stop(usage)

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
})

quant_dir <- positional[[1]]
design_path <- positional[[2]]
tx2gene_path <- positional[[3]]
output_dir <- positional[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
experiments <- strsplit(options$experiments, "+", fixed = TRUE)[[1]]
excluded <- if (nzchar(options$exclude)) strsplit(options$exclude, "+", fixed = TRUE)[[1]] else character()
min_samples <- as.integer(options$min_samples)
min_per_cell <- as.integer(options$min_per_cell)
cell_count <- as.numeric(options$cell_count)

samples <- read.csv(design_path, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("sample", "condition", "replicate", "run_accession", "experiment", "noise", "vibrio")
if (!all(required %in% colnames(samples))) stop("design sheet is missing required columns")
samples <- samples[samples$experiment %in% experiments & !samples$sample %in% excluded &
                     !samples$replicate %in% excluded, ]
for (exp in experiments) {
  for (n in c("silent", "noise")) {
    for (v in c("mock", "vibrio")) {
      if (sum(samples$experiment == exp & samples$noise == n & samples$vibrio == v) < 2) {
        stop(sprintf("fewer than two %s %s %s libraries", exp, n, v))
      }
    }
  }
}
samples$noise <- factor(samples$noise, levels = c("silent", "noise"))
samples$vibrio <- factor(samples$vibrio, levels = c("mock", "vibrio"))
samples$experiment <- factor(samples$experiment, levels = experiments)
rownames(samples) <- samples$sample
design <- if (length(experiments) > 1) ~ experiment + noise + vibrio + noise:vibrio else ~ noise + vibrio + noise:vibrio
if (nzchar(options$covariate)) {
  qc <- read.delim(file.path(quant_dir, "salmon_qc_summary.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  if (!options$covariate %in% colnames(qc)) stop(paste("salmon_qc_summary.tsv has no column", options$covariate))
  values <- as.numeric(qc[[options$covariate]][match(samples$sample, qc$sample)])
  if (any(is.na(values))) stop(paste("missing", options$covariate, "for some libraries"))
  samples$covariate <- as.numeric(scale(values))
  design <- update(design, ~ covariate + .)
}

quant_files <- file.path(quant_dir, samples$sample, "quant.sf")
names(quant_files) <- samples$sample
if (!all(file.exists(quant_files))) {
  stop(paste("missing Salmon quantification:", paste(quant_files[!file.exists(quant_files)], collapse = ", ")))
}
tx2gene <- read.delim(tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE)
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                ignoreTxVersion = FALSE, dropInfReps = TRUE)
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = design)
genes_imported <- nrow(dds)
dds <- dds[rowSums(counts(dds) >= 10) >= min_samples, ]
genes_after_count_filter <- nrow(dds)
dds <- estimateSizeFactors(dds)
detected <- counts(dds, normalized = TRUE) >= cell_count
cell <- interaction(samples$experiment, samples$noise, samples$vibrio, drop = TRUE)
measured_in_every_cell <- Reduce(`&`, lapply(levels(cell), function(level) {
  in_cell <- cell == level
  rowSums(detected[, in_cell, drop = FALSE]) >= min(min_per_cell, sum(in_cell))
}))
dds <- dds[measured_in_every_cell, ]
dds <- DESeq(dds)

coefficients <- resultsNames(dds)
weights <- function(terms) {
  vector <- setNames(numeric(length(coefficients)), coefficients)
  for (name in names(terms)) {
    if (!name %in% coefficients) stop(sprintf("no coefficient %s", name))
    vector[[name]] <- terms[[name]]
  }
  vector
}
contrasts <- list(
  vibrio_response_after_noise_vs_silent = c("noisenoise.vibriovibrio" = 1),
  vibrio_response_silent = c("vibrio_vibrio_vs_mock" = 1),
  vibrio_response_after_noise = c("vibrio_vibrio_vs_mock" = 1, "noisenoise.vibriovibrio" = 1),
  noise_effect_without_vibrio = c("noise_noise_vs_silent" = 1),
  noise_effect_after_vibrio = c("noise_noise_vs_silent" = 1, "noisenoise.vibriovibrio" = 1)
)

summary_rows <- list()
for (name in names(contrasts)) {
  result <- results(dds, contrast = weights(contrasts[[name]]), alpha = 0.05)
  table <- data.frame(feature_id_standardized = rownames(result), as.data.frame(result),
                      row.names = NULL, check.names = FALSE)
  table <- table[order(table$pvalue, na.last = TRUE), ]
  write.table(table, file.path(output_dir, paste0(name, "_deseq2_all_genes.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  summary_rows[[name]] <- data.frame(
    contrast = name, genes_with_padj = sum(!is.na(result$padj)),
    significant_padj_lt_0.05 = sum(result$padj < 0.05, na.rm = TRUE),
    higher = sum(result$padj < 0.05 & result$log2FoldChange > 0, na.rm = TRUE),
    lower = sum(result$padj < 0.05 & result$log2FoldChange < 0, na.rm = TRUE),
    nominal_p_lt_0.01 = sum(result$pvalue < 0.01, na.rm = TRUE))
}
summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(output_dir, "contrast_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste(deparse(design), collapse = ""),
             paste("experiments:", paste(experiments, collapse = ",")),
             paste("excluded:", if (length(excluded)) paste(excluded, collapse = ",") else "none"),
             paste("libraries:", nrow(samples)),
             paste("genes_imported:", genes_imported),
             paste("genes_after_count_filter (>= 10 counts in >=", min_samples, "libraries):", genes_after_count_filter),
             paste("cell_filter: normalized count >=", cell_count, "in >=", min_per_cell,
                   "libraries of every experiment x noise x vibrio cell"),
             paste("genes_tested:", nrow(dds))),
           file.path(output_dir, "design_formula.txt"))

normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
normalized <- cbind(feature_id_standardized = rownames(normalized), normalized)
write.table(normalized, file.path(output_dir, "normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
vst_data <- vst(dds, blind = TRUE)
groups <- if (length(experiments) > 1) c("experiment", "noise", "vibrio") else c("noise", "vibrio")
pca <- plotPCA(vst_data, intgroup = groups, returnData = TRUE)
write.csv(pca, file.path(output_dir, "sample_pca.csv"), row.names = FALSE)
write.csv(data.frame(component = c("PC1", "PC2"), variance_fraction = attr(pca, "percentVar")),
          file.path(output_dir, "sample_pca_variance.csv"), row.names = FALSE)
write.csv(cor(assay(vst_data)), file.path(output_dir, "sample_vst_correlations.csv"), quote = FALSE)

cooks <- assays(dds)[["cooks"]]
n_params <- length(coefficients)
cooks_cutoff <- if (ncol(dds) > n_params) qf(0.99, n_params, ncol(dds) - n_params) else NA_real_
write.table(data.frame(sample = samples$sample, experiment = samples$experiment, noise = samples$noise,
                       vibrio = samples$vibrio, size_factor_median = apply(normalizationFactors(dds), 2, median),
                       genes_above_cooks_cutoff = colSums(cooks > cooks_cutoff, na.rm = TRUE)),
            file.path(output_dir, "sample_deseq2_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

png(file.path(output_dir, "sample_pca.png"), width = 1400, height = 1000, res = 180)
print(plotPCA(vst_data, intgroup = c("noise", "vibrio")))
dev.off()
saveRDS(dds, file.path(output_dir, "noise_vibrio_dds.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
print(summary_table)
