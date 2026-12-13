usage <- paste(
  "usage: Rscript run_prjna466718_priming_deseq2.R QUANT_DIR DESIGN.csv TX2GENE.tsv OUTPUT_DIR",
  "[--timepoints=t0+24h+24h2+7d2] [--exclude=MUSSEL[+MUSSEL...]] [--min-samples=3]",
  "[--min-per-cell=2] [--cell-count=5]"
)
# PRJNA466718 (Rey-Campos et al. 2019): hemocytes from the same marked Mytilus galloprovincialis
# sampled at t0, 24 h after a first injection (24h), and 24 h and 7 d after a second (24h2, 7d2).
# One arm received Vibrio splendidus both times, the other filtered seawater (FSW).
#
# Mussels are nested in arm, so the model is the DESeq2 "individuals nested within groups" design:
#   ~ arm + arm:mussel + arm:timepoint
# with t0 as each mussel's baseline. The infection response at a time point is
# (vibrio:timepoint - fsw:timepoint); the priming contrast is the second-infection response minus
# the first-infection response, so time in captivity, repeated bleeding and season, shared by the
# two arms, cancel. Positive log2 fold changes are genes that respond more (or turn up) on
# re-exposure; negative ones respond less (dampened, the authors' "tolerized" direction).
#
# Every arm x time point cell enters the interaction, so a gene must be measured in each: at least
# --min-per-cell libraries (fewer if a cell has fewer) with a normalized count >= --cell-count. Without
# this, genes absent from a whole cell (sporadic or presence-absence genes, common in Mytilus) get
# log2 fold changes of 20-60 that the Wald test still calls significant.
args <- commandArgs(trailingOnly = TRUE)
is_option <- grepl("^--", args)
positional <- args[!is_option]
options <- list(timepoints = "t0+24h+24h2+7d2", exclude = "", min_samples = "3", min_per_cell = "2",
                cell_count = "5")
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
timepoints <- strsplit(options$timepoints, "+", fixed = TRUE)[[1]]
excluded <- if (nzchar(options$exclude)) strsplit(options$exclude, "+", fixed = TRUE)[[1]] else character()
min_samples <- as.integer(options$min_samples)
min_per_cell <- as.integer(options$min_per_cell)
cell_count <- as.numeric(options$cell_count)
if (!all(c("24h", "24h2") %in% timepoints)) stop("--timepoints must include 24h and 24h2")

samples <- read.csv(design_path, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("sample", "condition", "replicate", "run_accession", "arm", "timepoint", "individual")
if (!all(required %in% colnames(samples))) stop("design sheet is missing required columns")
samples <- samples[samples$timepoint %in% timepoints & !samples$replicate %in% excluded, ]
for (arm in c("fsw", "vibrio")) {
  for (tp in timepoints) {
    if (sum(samples$arm == arm & samples$timepoint == tp) < 2) {
      stop(sprintf("fewer than two %s libraries at %s", arm, tp))
    }
  }
}
samples$arm <- factor(samples$arm, levels = c("fsw", "vibrio"))
baseline <- if ("t0" %in% timepoints) "t0" else "24h"
samples$timepoint <- factor(samples$timepoint, levels = c(baseline, setdiff(timepoints, baseline)))
# Number mussels within arm (1, 2, 3) so arm:mussel is estimable alongside arm.
samples$mussel <- factor(ave(seq_len(nrow(samples)), samples$arm,
                             FUN = function(i) as.integer(factor(samples$individual[i]))))
rownames(samples) <- samples$sample
design <- ~ arm + arm:mussel + arm:timepoint
model_matrix <- model.matrix(design, samples)
# Mussel 3 does not exist in an arm that lost one to --exclude; drop its all-zero column.
model_matrix <- model_matrix[, colSums(model_matrix != 0) > 0, drop = FALSE]
if (qr(model_matrix)$rank < ncol(model_matrix)) stop("design is not full rank")

quant_files <- file.path(quant_dir, samples$sample, "quant.sf")
names(quant_files) <- samples$sample
if (!all(file.exists(quant_files))) {
  stop(paste("missing Salmon quantification:", paste(quant_files[!file.exists(quant_files)], collapse = ", ")))
}
tx2gene <- read.delim(tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE)
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                ignoreTxVersion = FALSE, dropInfReps = TRUE)
# The formula is only a placeholder: the fit uses the pruned model matrix, which stays valid
# when --exclude leaves an arm with two mussels.
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ arm)
genes_imported <- nrow(dds)
dds <- dds[rowSums(counts(dds) >= 10) >= min_samples, ]
genes_after_count_filter <- nrow(dds)
dds <- estimateSizeFactors(dds)
detected <- counts(dds, normalized = TRUE) >= cell_count
cell <- interaction(samples$arm, samples$timepoint, drop = TRUE)
measured_in_every_cell <- Reduce(`&`, lapply(levels(cell), function(level) {
  in_cell <- cell == level
  rowSums(detected[, in_cell, drop = FALSE]) >= min(min_per_cell, sum(in_cell))
}))
dds <- dds[measured_in_every_cell, ]
dds <- DESeq(dds, full = model_matrix)

coefficients <- colnames(model_matrix)
weights <- function(terms) {
  vector <- setNames(numeric(length(coefficients)), coefficients)
  for (name in names(terms)) {
    # Terms at the baseline time point are zero by construction and have no coefficient.
    if (grepl(paste0(":timepoint", baseline, "$"), name)) next
    if (!name %in% coefficients) stop(sprintf("no coefficient %s", name))
    vector[[name]] <- terms[[name]]
  }
  vector
}
response <- function(tp, sign = 1) {
  setNames(c(sign, -sign), c(sprintf("armvibrio:timepoint%s", tp), sprintf("armfsw:timepoint%s", tp)))
}
contrasts <- list(
  second_vs_first_infection_response = c(response("24h2"), response("24h", -1)),
  vibrio_second_vs_first_without_control = c("armvibrio:timepoint24h2" = 1, "armvibrio:timepoint24h" = -1),
  fsw_second_vs_first_injection = c("armfsw:timepoint24h2" = 1, "armfsw:timepoint24h" = -1)
)
if (baseline == "t0") {
  contrasts$first_infection_response_24h <- response("24h")
  contrasts$second_infection_response_24h2 <- response("24h2")
}
if ("7d2" %in% timepoints && baseline == "t0") {
  contrasts$infection_response_7d_after_second <- response("7d2")
}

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
    lower = sum(result$padj < 0.05 & result$log2FoldChange < 0, na.rm = TRUE))
}
summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(output_dir, "contrast_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste(deparse(design), collapse = ""),
             paste("timepoints:", paste(levels(samples$timepoint), collapse = ",")),
             paste("excluded:", if (length(excluded)) paste(excluded, collapse = ",") else "none"),
             paste("genes_imported:", genes_imported),
             paste("genes_after_count_filter (>= 10 counts in >=", min_samples, "libraries):", genes_after_count_filter),
             paste("cell_filter: normalized count >=", cell_count, "in >=", min_per_cell, "libraries of every arm x time point"),
             paste("genes_tested:", nrow(dds))),
           file.path(output_dir, "design_formula.txt"))

normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
normalized <- cbind(feature_id_standardized = rownames(normalized), normalized)
write.table(normalized, file.path(output_dir, "normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
vst_data <- vst(dds, blind = TRUE)
pca <- plotPCA(vst_data, intgroup = c("arm", "timepoint"), returnData = TRUE)
pca$individual <- samples[rownames(pca), "individual"]
write.csv(pca, file.path(output_dir, "sample_pca.csv"), row.names = FALSE)
write.csv(data.frame(component = c("PC1", "PC2"), variance_fraction = attr(pca, "percentVar")),
          file.path(output_dir, "sample_pca_variance.csv"), row.names = FALSE)
write.csv(cor(assay(vst_data)), file.path(output_dir, "sample_vst_correlations.csv"), quote = FALSE)

cooks <- assays(dds)[["cooks"]]
n_params <- ncol(model_matrix)
cooks_cutoff <- if (ncol(dds) > n_params) qf(0.99, n_params, ncol(dds) - n_params) else NA_real_
write.table(data.frame(sample = samples$sample, individual = samples$individual, arm = samples$arm,
                       timepoint = samples$timepoint, size_factor_median = apply(normalizationFactors(dds), 2, median),
                       genes_above_cooks_cutoff = colSums(cooks > cooks_cutoff, na.rm = TRUE)),
            file.path(output_dir, "sample_deseq2_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

png(file.path(output_dir, "sample_pca.png"), width = 1400, height = 1000, res = 180)
print(plotPCA(vst_data, intgroup = c("arm", "timepoint")))
dev.off()
saveRDS(dds, file.path(output_dir, "priming_dds.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
print(summary_table)
