# PRJNA561723: Mediterranean mussel digestive gland after glyphosate and AMPA

Iori et al. 2020 (Environ Res 182:108984). Mussels from the Lagoon of Venice were held 7 or 21 days in 100 µg/L glyphosate, 100 µg/L AMPA (its main degradation product), both, or clean seawater at 18 °C. Six single-mussel digestive gland libraries per group and day; HiSeq 4000, single-end 101 bp, stranded.

Three records, each against the day-21 controls, which they share (dependence group `PRJNA561723_padova_glyphosate`):

| Record | Contrast | Mussels | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles |
|---|---|---|---:|---:|---:|---|
| `MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723` | glyphosate v control, day 21 | 6 v 6 | 229 | 84 | 145 | 7-163 (median 73) |
| `MGAL_AMPA_D21_RNASEQ_PRJNA561723` | AMPA v control, day 21 | 6 v 6 | 43 | 5 | 38 | 12-438 (median 63) |
| `MGAL_GLYPHOSATE_AMPA_D21_RNASEQ_PRJNA561723` | both v control, day 21 | 6 v 6 | 95 | 22 | 73 | 13-260 (median 47) |

Day-7 fits, kept here and not recorded: glyphosate 58, AMPA 78, both 110 genes.

- **Model:** `~ sex + condition` (`scripts/run_mgal_toxicant_deseq2.sh`). Sex was scored by microscopy and is the first principal component in every fit, almost exactly (digestive gland carries gonad). The day-21 controls are 5 males and 1 female, so without sex in the model most genes change status (25-41% stay significant).
- **Calibration:** only glyphosate exceeds every shuffle. The mixture lies within the shuffle range and AMPA below its median, so those two records are weak or near-null contrasts.
- **Signal:** most significant genes are uncharacterized LOC genes; annotated ones include collagen, perlucin and complement C1q-like genes.
- **Identity:** expressed SNPs show 48 distinct mussels (`genotype_check.txt`; closest pair 0.177 against 0.031 for one RNA twice).
- **Tanks:** the tank layout is not reported; treatment may be confounded with a tank.

Files: `salmon_qc.tsv` (all 48 libraries), `sensitivity.txt` (`scripts/check_mgal_toxicant_sensitivity.R`), `genotype_check.txt`, `refseq_gene_annotations.tsv` (genes of the three records).
