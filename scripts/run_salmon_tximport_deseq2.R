usage <- paste(
  "usage: Rscript run_salmon_tximport_deseq2.R QUANT_DIR DESIGN.csv TX2GENE.tsv OUTPUT_DIR",
  "[--reference=control] [--test=selected] [--replicates=3] [--min-samples=3] [--ma-title=TITLE]",
  "[--covariate=COLUMN[+COLUMN...]] [--collapse-by=COLUMN[+COLUMN...]] [--tag-seq=yes]"
)
args <- commandArgs(trailingOnly = TRUE)
is_option <- grepl("^--", args)
positional <- args[!is_option]
# Defaults reproduce the original PRJNA694496 selected-versus-control analysis.
options <- list(reference = "control", test = "selected", replicates = "3", min_samples = "3", ma_title = NA,
                covariate = NA, collapse_by = NA, tag_seq = "no")
for (arg in args[is_option]) {
  parts <- regmatches(arg, regexec("^--([a-z-]+)=(.*)$", arg))[[1]]
  key <- if (length(parts) == 3) gsub("-", "_", parts[[2]]) else ""
  if (!key %in% names(options)) {
    stop(paste("unknown or malformed option:", arg, "\n", usage))
  }
  options[[key]] <- parts[[3]]
}
if (length(positional) != 4) {
  stop(usage)
}
reference <- options$reference
test <- options$test
# Exact per-condition replicate count to require; 0 accepts any count of at least two.
replicates <- as.integer(options$replicates)
min_samples <- as.integer(options$min_samples)
# Optional blocking factors (e.g. oyster lineage) added to the model as ~ covariate + condition;
# several are joined with "+" and enter the model in the order given.
covariates <- if (is.na(options$covariate) || !nzchar(options$covariate)) character() else
  strsplit(options$covariate, "+", fixed = TRUE)[[1]]
# Libraries that share these design columns are technical replicates of one RNA sample; their
# counts are summed so that each pool, not each library, is the unit of replication.
collapse_by <- if (is.na(options$collapse_by) || !nzchar(options$collapse_by)) character() else
  strsplit(options$collapse_by, "+", fixed = TRUE)[[1]]
# 3' tag-seq (e.g. QuantSeq) yields one read per transcript whatever its length, so counts are
# used without the tximport average-transcript-length offset.
if (!options$tag_seq %in% c("yes", "no")) {
  stop("--tag-seq must be yes or no")
}
tag_seq <- identical(options$tag_seq, "yes")
contrast <- paste0(test, "_vs_", reference)
ma_title <- if (is.na(options$ma_title)) paste(tools::toTitleCase(test), "versus", reference) else options$ma_title

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
})

quant_dir <- positional[[1]]
design_path <- positional[[2]]
tx2gene_path <- positional[[3]]
output_dir <- positional[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

samples <- read.csv(design_path, stringsAsFactors = FALSE, check.names = FALSE)
required_sample_columns <- c("sample", "condition", "replicate", "run_accession")
if (!all(required_sample_columns %in% colnames(samples))) {
  stop("design sheet is missing required columns")
}
if (anyDuplicated(samples$sample)) {
  stop("sample names must be unique")
}
if (length(collapse_by) > 0) {
  if (!all(collapse_by %in% colnames(samples))) {
    stop(sprintf("design sheet has no column(s) %s", paste(setdiff(collapse_by, colnames(samples)), collapse = ", ")))
  }
  pool <- do.call(paste, c(unname(as.list(samples[collapse_by])), sep = "_"))
  model_columns <- intersect(c("condition", covariates), colnames(samples))
  if (any(sapply(model_columns, function(column) any(tapply(samples[[column]], pool, function(x) length(unique(x))) > 1)))) {
    stop("a collapsed pool spans more than one condition or covariate level")
  }
  libraries <- samples
  libraries$pool <- pool
}
pool_samples <- if (length(collapse_by) > 0) libraries[!duplicated(libraries$pool), ] else samples
condition_counts <- table(pool_samples$condition)
levels_present <- all(c(reference, test) %in% names(condition_counts))
group_sizes <- if (levels_present) as.integer(condition_counts[c(reference, test)]) else integer()
if (!levels_present ||
    (replicates > 0 && !identical(group_sizes, c(replicates, replicates))) ||
    (replicates == 0 && any(group_sizes < 2))) {
  stop(sprintf("expected %s %s and %s %s samples",
               if (replicates > 0) replicates else "at least two", reference,
               if (replicates > 0) replicates else "at least two", test))
}

quant_files <- file.path(quant_dir, samples$sample, "quant.sf")
names(quant_files) <- samples$sample
if (!all(file.exists(quant_files))) {
  stop(paste("missing Salmon quantification:", paste(quant_files[!file.exists(quant_files)], collapse = ", ")))
}

tx2gene <- read.delim(tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("transcript_id", "gene_id") %in% colnames(tx2gene))) {
  stop("tx2gene table must contain transcript_id and gene_id")
}
txi <- tximport(
  quant_files,
  type = "salmon",
  tx2gene = tx2gene[, c("transcript_id", "gene_id")],
  ignoreTxVersion = FALSE,
  # Salmon was run without bootstraps; avoid requiring jsonlite solely to
  # inspect inferential-replicate metadata that do not exist for this run.
  dropInfReps = TRUE
)

if (length(collapse_by) > 0) {
  pools <- unique(libraries$pool)
  members <- lapply(pools, function(p) libraries$sample[libraries$pool == p])
  txi$counts <- sapply(members, function(m) rowSums(txi$counts[, m, drop = FALSE]))
  txi$abundance <- sapply(members, function(m) rowMeans(txi$abundance[, m, drop = FALSE]))
  txi$length <- sapply(members, function(m) rowMeans(txi$length[, m, drop = FALSE]))
  colnames(txi$counts) <- colnames(txi$abundance) <- colnames(txi$length) <- pools
  samples <- libraries[!duplicated(libraries$pool), ]
  samples$run_accession <- sapply(members, function(m) paste(libraries$run_accession[match(m, libraries$sample)], collapse = ";"))
  samples$sample <- samples$pool
  samples$replicate <- samples$pool
  samples$pool <- NULL
  write.csv(data.frame(pool = libraries$pool, library = libraries$sample, run_accession = libraries$run_accession),
            file.path(output_dir, "collapsed_pools.csv"), row.names = FALSE)
}
samples$condition <- factor(samples$condition, levels = c(reference, test))
rownames(samples) <- samples$sample
model <- ~ condition
for (covariate in covariates) {
  if (!covariate %in% colnames(samples)) {
    stop(sprintf("design sheet has no column '%s'", covariate))
  }
  samples[[covariate]] <- factor(samples[[covariate]])
  if (nlevels(samples[[covariate]]) < 2) {
    stop(sprintf("covariate '%s' needs at least two levels", covariate))
  }
  # A covariate whose every level sits within one condition is aliased with it and cannot be fit.
  # Some single-condition levels are allowed (e.g. a sequencing pool holding one arm only): the
  # condition effect is then estimated from the levels that carry both, and the rank check
  # below still refuses any combination that leaves it unidentifiable.
  if (all(rowSums(table(samples[[covariate]], samples$condition) > 0) < 2)) {
    stop(sprintf("covariate '%s' is confounded with condition", covariate))
  }
}
if (length(covariates) > 0) {
  model <- as.formula(paste("~", paste(c(covariates, "condition"), collapse = " + ")))
  # Covariates that pass the check above one at a time can still be aliased with each other
  # or, together, with condition; either leaves the model without a unique fit.
  design_matrix <- model.matrix(model, samples)
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    stop(sprintf("model %s is not full rank", paste(deparse(model), collapse = "")))
  }
}
dds <- if (tag_seq) {
  DESeqDataSetFromMatrix(round(txi$counts), colData = samples, design = model)
} else {
  DESeqDataSetFromTximport(txi, colData = samples, design = model)
}
genes_imported <- nrow(dds)
keep <- rowSums(counts(dds) >= 10) >= min_samples
dds <- dds[keep, ]
dds <- DESeq(dds)

result <- results(dds, contrast = c("condition", test, reference), alpha = 0.05)
result_table <- data.frame(
  feature_id_standardized = rownames(result),
  as.data.frame(result),
  row.names = NULL,
  check.names = FALSE
)
result_table <- result_table[order(result_table$pvalue, na.last = TRUE), ]
write.table(
  result_table,
  file.path(output_dir, paste0(contrast, "_deseq2_all_genes.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
normalized$feature_id_standardized <- rownames(normalized)
normalized <- normalized[, c("feature_id_standardized", samples$sample)]
write.table(
  normalized,
  file.path(output_dir, paste0(contrast, "_normalized_counts.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# vst() subsamples 1000 genes to fit the dispersion trend; smaller sets (e.g. pipeline tests) need the full transform.
vst_data <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)
pca_data <- plotPCA(vst_data, intgroup = "condition", returnData = TRUE)
write.csv(pca_data, file.path(output_dir, "sample_pca.csv"), row.names = FALSE)
write.csv(data.frame(component = c("PC1", "PC2"),
                     variance_fraction = attr(pca_data, "percentVar")),
          file.path(output_dir, "sample_pca_variance.csv"), row.names = FALSE)
correlations <- cor(assay(vst_data))
write.csv(correlations, file.path(output_dir, "sample_vst_correlations.csv"), quote = FALSE)

# Retain diagnostics for every library; flags require review, not automatic removal.
cooks <- assays(dds)[["cooks"]]
model_matrix <- attr(dds, "modelMatrix")
n_params <- if (is.null(model_matrix)) ncol(model.matrix(design(dds), colData(dds))) else ncol(model_matrix)
n_samples <- ncol(dds)
cooks_cutoff <- if (n_samples > n_params) qf(0.99, n_params, n_samples - n_params) else NA_real_
sample_qc <- data.frame(sample = samples$sample, condition = samples$condition,
                        # Tag-seq runs have one size factor per library instead of per-gene factors.
                        normalization_factor_median = if (is.null(normalizationFactors(dds))) {
                          unname(sizeFactors(dds))
                        } else {
                          apply(normalizationFactors(dds), 2, median, na.rm = TRUE)
                        },
                        genes_above_cooks_cutoff = colSums(cooks > cooks_cutoff, na.rm = TRUE))
write.table(sample_qc, file.path(output_dir, "sample_deseq2_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
gene_qc <- data.frame(feature_id_standardized = rownames(dds),
                      max_cooks = apply(cooks, 1, max, na.rm = TRUE))
write.table(gene_qc, file.path(output_dir, "gene_cooks_distances.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
summary_table <- data.frame(
  metric = c("genes_imported", "genes_after_count_filter", "genes_with_pvalue",
             "genes_with_padj", "significant_padj_lt_0.05", paste0(test, "_higher"), paste0(test, "_lower"),
             "cooks_cutoff"),
  value = c(genes_imported, nrow(dds), sum(!is.na(result$pvalue)), sum(!is.na(result$padj)),
            sum(result$padj < 0.05, na.rm = TRUE),
            sum(result$padj < 0.05 & result$log2FoldChange > 0, na.rm = TRUE),
            sum(result$padj < 0.05 & result$log2FoldChange < 0, na.rm = TRUE), cooks_cutoff))
# Kept out of the numeric summary table so its value column stays numeric.
writeLines(paste(deparse(model), collapse = ""), file.path(output_dir, "design_formula.txt"))
write.table(summary_table, file.path(output_dir, "analysis_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(output_dir, "sample_pca.pdf"), width = 7, height = 5)
print(plotPCA(vst_data, intgroup = "condition"))
dev.off()

png(file.path(output_dir, "sample_pca.png"), width = 1400, height = 1000, res = 180)
print(plotPCA(vst_data, intgroup = "condition"))
dev.off()
png(file.path(output_dir, paste0(contrast, "_MA.png")), width = 1400, height = 1000, res = 180)
plotMA(result, main = ma_title, alpha = 0.05)
dev.off()
png(file.path(output_dir, "sample_correlations.png"), width = 1200, height = 1200, res = 180)
heatmap(correlations, symm = TRUE, margins = c(10, 10),
        main = "VST sample correlations", scale = "none")
dev.off()

if (requireNamespace("apeglm", quietly = TRUE)) {
  coefficient <- grep(paste0("condition_", contrast), resultsNames(dds), value = TRUE, fixed = TRUE)
  if (length(coefficient) == 1) {
    shrunk <- lfcShrink(dds, coef = coefficient, type = "apeglm")
    shrunk_table <- data.frame(
      feature_id_standardized = rownames(shrunk),
      as.data.frame(shrunk),
      row.names = NULL,
      check.names = FALSE
    )
    write.table(
      shrunk_table,
      file.path(output_dir, paste0(contrast, "_deseq2_apeglm_ranking.tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      na = ""
    )
  }
}

saveRDS(dds, file.path(output_dir, paste0(contrast, "_dds.rds")))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

# Versions that actually ran, checked against the evidence rows' analysis_method at export.
# Salmon's comes from each library's cmd_info.json, read without requiring jsonlite.
salmon_versions <- unique(unlist(lapply(file.path(dirname(quant_files), "cmd_info.json"), function(path) {
  if (!file.exists(path)) return(NA_character_)
  lines <- readLines(path, warn = FALSE)
  hit <- regmatches(lines, regexec('"salmon_version"[[:space:]]*:[[:space:]]*"([^"]+)"', lines))
  found <- unlist(lapply(hit, function(match) if (length(match) == 2) match[[2]] else NULL))
  if (length(found)) found[[1]] else NA_character_
})))
write.table(
  data.frame(
    tool = c("R", "DESeq2", "tximport", "Salmon"),
    version = c(
      paste(R.version$major, R.version$minor, sep = "."),
      as.character(packageVersion("DESeq2")),
      as.character(packageVersion("tximport")),
      if (anyNA(salmon_versions)) "unrecorded" else paste(sort(salmon_versions), collapse = ";")
    )
  ),
  file.path(output_dir, "tool_versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)
