usage <- paste(
  "usage: Rscript run_prjna384801_population_deseq2.R QUANT_DIR DESIGN.csv TX2GENE.tsv OUTPUT_DIR",
  "[--min-samples=3] [--min-per-cell=2] [--cell-count=5]"
)
# PRJNA384801 (Maynard et al. 2018): do three Olympia oyster populations respond differently to 5 ppt?
#
# Model: ~ lane + population + condition + population:condition, one whole oyster per library.
# - Omnibus test: likelihood ratio against ~ lane + population + condition (2 df).
# - Wald contrasts: each pairwise difference between population responses, each population against the
#   mean of the other two, the response within each population, and population differences at 33 ppt.
# An interaction is measured on every population x salinity cell, so a gene needs a normalized count
# >= --cell-count in at least --min-per-cell libraries of each of the six cells.
args <- commandArgs(trailingOnly = TRUE)
is_option <- grepl("^--", args)
positional <- args[!is_option]
options <- list(min_samples = "3", min_per_cell = "2", cell_count = "5")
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
output_dir <- positional[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
samples <- read.csv(positional[[2]], stringsAsFactors = FALSE, check.names = FALSE)
codes <- c(LL = "Loch Lomond", MA = "Marshall", OP = "Oyster Point")
samples$population <- factor(names(codes)[match(samples$population, codes)], levels = names(codes))
samples$condition <- factor(samples$condition, levels = c("control", "low_salinity"))
samples$lane <- factor(samples$lane)
rownames(samples) <- samples$sample
cell_sizes <- table(samples$population, samples$condition)
if (any(is.na(samples$population)) || any(cell_sizes < 2)) stop("every population x salinity cell needs two libraries")

quant_files <- setNames(file.path(quant_dir, samples$sample, "quant.sf"), samples$sample)
stopifnot(all(file.exists(quant_files)))
tx2gene <- read.delim(positional[[3]], stringsAsFactors = FALSE)
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                ignoreTxVersion = FALSE, dropInfReps = TRUE)
full <- ~ lane + population + condition + population:condition
reduced <- ~ lane + population + condition
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = full)
dds <- dds[rowSums(counts(dds) >= 10) >= as.integer(options$min_samples), ]
dds <- estimateSizeFactors(dds)
detected <- counts(dds, normalized = TRUE) >= as.numeric(options$cell_count)
cell <- interaction(samples$population, samples$condition)
dds <- dds[Reduce(`&`, lapply(levels(cell), function(level) {
  rowSums(detected[, cell == level, drop = FALSE]) >= as.integer(options$min_per_cell)
})), ]
dds <- DESeq(dds)
omnibus <- nbinomLRT(dds, reduced = reduced)

coefficients <- resultsNames(dds)
low <- "condition_low_salinity_vs_control"
response <- list(LL = setNames(1, low),
                 MA = setNames(c(1, 1), c(low, "populationMA.conditionlow_salinity")),
                 OP = setNames(c(1, 1), c(low, "populationOP.conditionlow_salinity")))
baseline <- list(LL = numeric(), MA = c("population_MA_vs_LL" = 1), OP = c("population_OP_vs_LL" = 1))
as_weights <- function(terms) {
  vector <- setNames(numeric(length(coefficients)), coefficients)
  stopifnot(all(names(terms) %in% coefficients))
  vector[names(terms)] <- terms
  vector
}
difference <- function(set, a, b) as_weights(set[[a]]) - as_weights(set[[b]])
against_rest <- function(set, a) {
  others <- setdiff(names(codes), a)
  as_weights(set[[a]]) - (as_weights(set[[others[[1]]]]) + as_weights(set[[others[[2]]]])) / 2
}
contrasts <- list()
for (pop in names(codes)) contrasts[[paste0("response_", pop)]] <- as_weights(response[[pop]])
for (pair in list(c("LL", "MA"), c("LL", "OP"), c("OP", "MA"))) {
  contrasts[[paste0("response_", pair[[1]], "_minus_", pair[[2]])]] <- difference(response, pair[[1]], pair[[2]])
}
for (pop in names(codes)) {
  contrasts[[paste0("response_", pop, "_minus_others")]] <- against_rest(response, pop)
  contrasts[[paste0("baseline_", pop, "_minus_others")]] <- against_rest(baseline, pop)
}

write_result <- function(result, name) {
  table <- data.frame(feature_id_standardized = rownames(result), as.data.frame(result), row.names = NULL)
  write.table(table[order(table$pvalue, na.last = TRUE), ], file.path(output_dir, paste0(name, "_deseq2_all_genes.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  directed <- name != "omnibus_population_by_salinity"
  significant <- !is.na(result$padj) & result$padj < 0.05
  data.frame(contrast = name, genes_with_pvalue = sum(!is.na(result$pvalue)), significant_padj_lt_0.05 = sum(significant),
             higher = if (directed) sum(significant & result$log2FoldChange > 0) else NA,
             lower = if (directed) sum(significant & result$log2FoldChange < 0) else NA,
             nominal_p_lt_0.01 = sum(result$pvalue < 0.01, na.rm = TRUE))
}
# The log2 fold change column of the omnibus table is one coefficient, not the tested quantity.
rows <- list(write_result(results(omnibus, alpha = 0.05), "omnibus_population_by_salinity"))
for (name in names(contrasts)) {
  rows[[length(rows) + 1]] <- write_result(results(dds, contrast = contrasts[[name]], alpha = 0.05), name)
}
summary_table <- do.call(rbind, rows)
write.table(summary_table, file.path(output_dir, "contrast_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
writeLines(c(paste(deparse(full), collapse = ""), paste("reduced:", paste(deparse(reduced), collapse = "")),
             paste("libraries:", nrow(samples)), paste("genes_tested:", nrow(dds)), capture.output(cell_sizes)),
           file.path(output_dir, "design_formula.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
print(summary_table)
