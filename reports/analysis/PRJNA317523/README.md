# Gill RNA-seq of Sydney rock oysters from elevated-CO2 lines: blocked

PRJNA317523 (Macquarie University, 2016): gill of ten F1 adult *Saccostrea glomerata*, five from lines held at elevated CO2 and five from lines held at ambient CO2. It probably belongs to Goncalves et al. 2017 (doi:10.1111/mec.14333), but no source we found states the accession.

**AREE does not use this contrast.** Library quality separates the two groups completely, so a CO2 effect cannot be told apart from RNA quality or library preparation. This comes from a pilot of 1 million read pairs per library; more reads would not change it.

| Per library | Ambient CO2 (5) | Elevated CO2 (5) |
|---|---:|---:|
| Read pairs from ribosomal RNA | 33-56% | 3-6% |
| Read pairs counted in genes | 25-36% | 56-57% |
| Mean fragment length | 148-160 bp | 124-133 bp |
| GC content | 44-48% | 40-41% |
| Duplicates | 12-21% | 4-6% |

All ten libraries share one sequencing lane, so the difference arose before sequencing.

## Why the gene list is not reported

1. **The groups differ, but the cause is unknown.** The pilot fit finds 563 genes at FDR < 0.05. The largest count from any of the 125 other 5 v 5 splits is 75 (median 2). A shuffle test cannot tell a CO2 effect from a preparation effect that follows the same groups.
2. **The signal depends on gene length.** Genes lower in the elevated-CO2 group have a median length of about 4,500 bases, against 1,800 for genes that do not change.
3. **No correction settles it.** Taking out the gene-length trend leaves 408 genes, 331 of them in the primary list. Adding rRNA percentage to the model leaves 7, but rRNA follows the groups so closely (r = -0.96) that this would remove a real effect too.

Some of the 563 genes may respond to CO2. These data cannot show which.

## Other checks

- **Outliers:** amb2 is just below the pilot's cut-off (0.851 against 0.855).
- **Individuals:** expressed SNPs (1,947 sites) show no repeated oyster. The groups diverge slightly more than most random splits (8th of 126), so a family difference is possible but not shown.
- **Not known:** tanks, families, CO2 levels and whether the sequenced oysters were themselves exposed. The probable paper is paywalled and has not been read.

## Files

- `library_checks.tsv`: one row per library.
- `fit_checks.tsv`: number of significant genes under each fit.
- `scripts/check_prjna317523_pilot.R` makes both from the pilot reads.
