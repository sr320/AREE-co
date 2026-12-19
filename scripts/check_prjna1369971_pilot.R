#!/usr/bin/env Rscript
# Pilot checks for MEDU_HEAT_RNASEQ_PRJNA1369971 (Norwegian blue mussel gill, 15, 20 and 25 C).
#
# Usage: Rscript scripts/check_prjna1369971_pilot.R PILOT_DIR TX2GENE OUT_DIR
#
# PILOT_DIR holds, for spots 2,000,001-3,000,000 of each of the 61 runs (fastq-dump -N/-X --split-files):
#   design.tsv        run, name, source (AUS or INN), temp (15, 20, 25), time (T1 or T2)
#   qc/RUN.json       fastp --detect_adapter_for_pe report
#   salmon/RUN/       salmon quant -l A --validateMappings --seqBias --gcBias on the GCF_963676685.1
#                     transcripts (transcript-only index)
# TX2GENE has columns transcript, GeneID, gene_biotype, description (no header).
suppressMessages({library(tximport); library(DESeq2)})
args <- commandArgs(TRUE)
pilot <- args[1]; out <- args[3]
design <- read.delim(file.path(pilot, "design.tsv"), colClasses = "character")
rownames(design) <- design$name
design$temp <- factor(design$temp, c("15", "20", "25"))
design$block <- factor(paste(design$source, design$time, sep = "_"))
tx2gene <- read.delim(args[2], header = FALSE, quote = "")
rrna <- tx2gene[[1]][tx2gene[[3]] == "rRNA"]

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
  data.frame(run = run, library = design$name[i], source = design$source[i], temp = design$temp[i],
             time = design$time[i], read_pairs = pairs,
             percent_mapped = json_number(meta, "percent_mapped"),
             percent_rrna = 100 * sum(quant$NumReads[quant$Name %in% rrna]) / pairs,
             mean_fragment_length = json_number(meta, "frag_length_mean"),
             percent_gc = 100 * json_number(fastp, "gc_content", '"after_filtering"'),
             percent_duplicates = 100 * json_number(fastp, "rate", '"duplication"'),
             percent_q30 = 100 * json_number(fastp, "q30_rate", '"after_filtering"'))
}))

files <- setNames(file.path(pilot, "salmon", design$run, "quant.sf"), design$name)
keep_tx <- tx2gene[!(tx2gene[[1]] %in% rrna), 1:2]
txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = keep_tx, dropInfReps = TRUE))
all <- suppressMessages(DESeqDataSetFromTximport(txi, design, ~block + temp))
all <- all[rowSums(counts(all) >= 5) >= 5, ]
vsd <- vst(all, blind = TRUE)
correlation <- cor(assay(vsd))
diag(correlation) <- NA
libraries$median_correlation <- apply(correlation, 1, median, na.rm = TRUE)
cutoff <- median(libraries$median_correlation) - 3 * mad(libraries$median_correlation)
libraries$below_outlier_cutoff <- libraries$median_correlation < cutoff
pca <- prcomp(t(assay(vsd)[order(-apply(assay(vsd), 1, var))[1:2000], ]))
explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
libraries$PC1 <- pca$x[, 1]; libraries$PC2 <- pca$x[, 2]
numeric <- sapply(libraries, is.numeric)
libraries[numeric] <- lapply(libraries[numeric], round, 3)
write.table(libraries, file.path(out, "library_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Which design factor do the technical measures and the main axes of expression follow?
measures <- c("percent_mapped", "percent_rrna", "mean_fragment_length", "percent_gc", "percent_duplicates",
              "PC1", "PC2")
association <- do.call(rbind, lapply(measures, function(m) {
  p <- sapply(c("source", "temp", "time"), function(f) {
    model <- lm(libraries[[m]] ~ libraries$source + libraries$temp + libraries$time)
    anova(model)[paste0("libraries$", f), "Pr(>F)"]
  })
  data.frame(measure = m, p_source = signif(p[1], 2), p_temp = signif(p[2], 2), p_time = signif(p[3], 2),
             mean_15 = round(mean(libraries[[m]][libraries$temp == "15"]), 2),
             mean_20 = round(mean(libraries[[m]][libraries$temp == "20"]), 2),
             mean_25 = round(mean(libraries[[m]][libraries$temp == "25"]), 2))
}))
association$note <- ""
association$note[association$measure %in% c("PC1", "PC2")] <- paste0(explained[1:2], "% of variance")
write.table(association, file.path(out, "design_associations.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

# Primary contrast at pilot depth: 25 v 15 C within source x time blocks, 20 v 20 libraries.
primary_samples <- design$temp != "20"
dds <- all[, primary_samples]
dds$temp <- droplevels(dds$temp)
fit <- function(object) suppressMessages(results(DESeq(object, quiet = TRUE), alpha = 0.05,
                                                 contrast = c("temp", "25", "15")))
hits <- function(x) which(x$padj < 0.05)
rows <- list()
add <- function(check, x, note = "") rows[[length(rows) + 1]] <<- data.frame(
  check = check, libraries = NA, significant = length(hits(x)), higher = sum(x$log2FoldChange[hits(x)] > 0),
  lower = sum(x$log2FoldChange[hits(x)] < 0), note = note)
primary <- fit(dds)
add("primary_25_v_15", primary, sprintf("%d genes tested; ~ source x time block + temperature", nrow(dds)))
rows[[1]]$libraries <- ncol(dds)

covariate <- dds
covariate$mapped <- as.numeric(scale(libraries$percent_mapped[primary_samples]))
design(covariate) <- ~block + mapped + temp
mapped_fit <- fit(covariate)
add("mapping_rate_as_covariate", mapped_fit, sprintf("%d also in the primary list",
    length(intersect(hits(primary), hits(mapped_fit)))))

for (b in levels(dds$block)) {
  sub <- dds[, dds$block == b]
  design(sub) <- ~temp
  x <- fit(sub)
  add(paste0("block_", b), x, sprintf("%d also in the primary list; %d of %d shared in the same direction",
      length(intersect(hits(primary), hits(x))),
      sum(sign(x$log2FoldChange[hits(primary)]) == sign(primary$log2FoldChange[hits(primary)]), na.rm = TRUE),
      length(hits(primary))))
  rows[[length(rows)]]$libraries <- ncol(sub)
}

# Label shuffles that keep the 5 v 5 layout inside every block.
set.seed(1369971)
shuffled <- replicate(20, {
  object <- dds
  temp <- as.character(object$temp)
  for (b in levels(object$block)) {
    i <- which(object$block == b)
    temp[i] <- sample(temp[i])
  }
  object$temp <- factor(temp, c("15", "25"))
  length(hits(fit(object)))
})
fits <- do.call(rbind, rows)
fits <- rbind(fits, data.frame(check = "label_shuffles_within_block", libraries = ncol(dds),
  significant = max(shuffled), higher = NA, lower = NA,
  note = sprintf("largest of 20 shuffles; median %g; counts %s", median(shuffled),
                 paste(sort(shuffled), collapse = ","))))
write.table(fits, file.path(out, "fit_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

top <- head(primary[order(primary$padj), ], 30)
annotation <- unique(tx2gene[, 2:4]); annotation <- annotation[!duplicated(annotation[[1]]), ]
top <- data.frame(gene = rownames(top), log2_change = round(top$log2FoldChange, 2), padj = signif(top$padj, 2),
                  description = annotation[[3]][match(rownames(top), annotation[[1]])])
write.table(top, file.path(out, "top_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("outlier cut-off %.3f; PC1 %.1f%%, PC2 %.1f%%\n", cutoff, explained[1], explained[2]))
