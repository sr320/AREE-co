#!/usr/bin/env Rscript
# Does a fitted contrast find more genes than the same model with shuffled labels?
# Reads the dds saved by run_salmon_tximport_deseq2.R, refits it with the true labels (the count must match
# the saved fit), then with shuffled labels:
#   near_balanced  labels permuted within the model's blocks; of those labelings, the ones least correlated
#                  with the true labels (within 0.1 of the smallest absolute correlation), so little of the
#                  real effect leaks into the null
#   larger_group   treated-size groups drawn from the larger group only, other group dropped; for unblocked
#                  designs with uneven groups, where the few treated samples would distort the null
# Usage: check_label_shuffles.R RECORD_ID DDS OUTPUT_TSV [SHUFFLES] [THREADS]
suppressMessages({library(DESeq2); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
record <- args[1]; saved <- readRDS(args[2]); output <- args[3]
wanted <- if (length(args) > 3) as.integer(args[4]) else 40L
threads <- if (length(args) > 4) as.integer(args[5]) else 4L

data <- as.data.frame(colData(saved))
labels <- droplevels(data$condition)
stopifnot(nlevels(labels) == 2)
blocks <- setdiff(all.vars(design(saved)), "condition")
strata <- if (length(blocks)) interaction(data[blocks], drop = TRUE) else factor(rep("all", nrow(data)))

refit <- function(keep, treated) {
  part <- data[keep, c("sample", blocks), drop = FALSE]
  for (b in blocks) part[[b]] <- droplevels(factor(part[[b]]))
  part$condition <- factor(ifelse(treated, "treated", "reference"), levels = c("reference", "treated"))
  dds <- DESeqDataSetFromMatrix(counts(saved)[, keep], part, design(saved))
  if ("avgTxLength" %in% assayNames(saved)) assay(dds, "avgTxLength", withDimnames = FALSE) <- assay(saved, "avgTxLength")[, keep]
  fitted <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  sum(results(fitted, contrast = c("condition", "treated", "reference"), alpha = 0.05)$padj < 0.05, na.rm = TRUE)
}

truth <- labels == levels(labels)[2]
everyone <- rep(TRUE, length(truth))
saved_count <- sum(results(saved, alpha = 0.05)$padj < 0.05, na.rm = TRUE)
real <- refit(everyone, truth)
if (real != saved_count) stop(record, ": refit gives ", real, " genes, saved fit ", saved_count)

centred <- function(x) x - ave(as.numeric(x), strata)
key <- function(x) paste(as.integer(x), collapse = "")
set.seed(281)
pool <- list()
for (i in seq_len(20000)) {
  shuffled <- truth
  for (s in levels(strata)) { at <- which(strata == s); shuffled[at] <- truth[at][sample.int(length(at))] }
  # A labeling and its mirror image are the same test.
  if (is.null(pool[[key(shuffled)]]) && is.null(pool[[key(!shuffled)]])) pool[[key(shuffled)]] <- shuffled
  if (length(pool) >= 3000) break
}
leak <- abs(sapply(pool, function(x) cor(centred(x), centred(truth))))
near <- pool[leak <= min(leak) + 0.1]
distinct <- length(near)
near <- near[sample.int(length(near), min(wanted, length(near)))]
run <- function(tasks) unlist(mclapply(tasks, function(task) refit(task$keep, task$treated), mc.cores = threads, mc.preschedule = FALSE))
null <- list(near_balanced = list(available = distinct, counts = run(lapply(near, function(x) list(keep = everyone, treated = x)))))

small <- min(table(labels)); large <- names(which.max(table(labels)))
if (!length(blocks) && max(table(labels)) >= 2 * small + 2) {
  members <- which(labels == large)
  picks <- combn(members, small, simplify = FALSE)
  distinct <- length(picks)
  picks <- picks[sample.int(length(picks), min(wanted, length(picks)))]
  keep <- labels == large
  null$larger_group <- list(available = distinct, counts = run(lapply(picks, function(p) list(keep = keep, treated = which(keep) %in% p))))
}
rows <- do.call(rbind, lapply(names(null), function(kind) {
  n <- null[[kind]]$counts
  stopifnot(is.numeric(n))
  data.frame(study_id = record, design = paste(deparse(design(saved)), collapse = ""), groups = paste(sum(truth), "v", sum(!truth)),
             null = kind, significant = real, labelings_available = null[[kind]]$available, shuffles = length(n), median = median(n),
             q90 = unname(quantile(n, 0.9)), max = max(n), at_least_real = sum(n >= real), counts = paste(sort(n), collapse = ","))
}))
write.table(rows, output, sep = "\t", quote = FALSE, row.names = FALSE)
print(rows[, 1:11], row.names = FALSE)
