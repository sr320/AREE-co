# PRJNA611904: Mediterranean mussel digestive gland after carbamazepine and low pH

Mezzelani et al. 2021 (Environ Int 146:106269). Adriatic mussels were held 28 days at 13 °C in duplicate tanks under control conditions (pH 8.10), 1 µg/L carbamazepine, pH 7.6 (about 1,700 µatm pCO2), or both. Five libraries per group, each RNA from a pool of 5 digestive glands; HiSeq 4000, single-end 101 bp, stranded.

Three records, each against the controls, which they share (dependence group `PRJNA611904_ancona_carbamazepine_ph`):

| Record | Contrast | Pools | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles |
|---|---|---|---:|---:|---:|---|
| `MGAL_CBZ_RNASEQ_PRJNA611904` | carbamazepine v control | 5 v 5 | 57 | 28 | 29 | 0-329 (median 17) |
| `MGAL_LOW_PH_RNASEQ_PRJNA611904` | pH 7.6 v 8.1 | 5 v 5 | 226 | 181 | 45 | 0-190 (median 26) |
| `MGAL_CBZ_LOW_PH_RNASEQ_PRJNA611904` | carbamazepine at pH 7.6 v control | 5 v 5 | 155 | 113 | 42 | 1-410 (median 46) |

Kept here and not recorded: carbamazepine at pH 7.6 against pH 7.6 alone, 48 genes (11 higher, 37 lower).

- **Depth:** most reads are mitochondrial rRNA, which is not in the RefSeq transcripts or their decoys. 2.9-41.5% of reads map (0.4-16.3 M per library), about a 40-fold spread. Depth is only weakly related to the main axes of variation (|r| ≤ 0.43 with PC1).
- **Calibration:** only low pH exceeds every shuffle. With mapping rate as a covariate, low pH keeps 70% of its genes, while the combined treatment keeps only 9%.
- **Signal:** the low-pH increases include 39 ribosomal protein genes. Low-pH libraries also map at a higher rate (14.0% against 8.3%), so part of that may reflect library composition rather than a translational response.
- **Identity:** at this depth the expressed-SNP check is only partly informative. 118 of 190 pairs share enough sites and none is a duplicate; four libraries cannot be compared (`genotype_check.txt`).
- **Tanks:** each treatment had 2 tanks, but which tank each pool came from is not published.

Files: `salmon_qc.tsv`, `sensitivity.txt`, `genotype_check.txt`, `refseq_gene_annotations.tsv`.
