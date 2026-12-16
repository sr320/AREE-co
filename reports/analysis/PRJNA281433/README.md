# Sydney rock oysters fed pyrene and fluoranthene for one week

PRJNA281433 (Ertl et al. 2016, doi:10.1016/j.aquatox.2016.05.012): wild adult *Saccostrea glomerata*, one tissue pool (gill, mantle, adductor, gonad, digestive tissue) per oyster. Six were fed flour spiked with the two hydrocarbons (PAH) and six solvent-treated flour. Reads are quantified against the sister species *S. cuccullata* (`scripts/run_prjna281433_salmon.sh`).

## Findings

1. **No PAH response can be told apart from chance.** The primary fit finds 28 of 29,015 genes at FDR < 0.05 (14 higher, 14 lower). Shuffling the labels does as well or better: 60 near-balanced shuffles give a median of 43.5 genes, and 51 of them give at least 28.
2. **Most of the 28 genes look like differences between individuals.** 19 have 10 reads in no more than half of the oysters. Asking for 10 reads in at least 8 oysters leaves 3 significant genes.
3. **Detoxification genes do not respond.** None of 195 reaches FDR < 0.05. The authors reported 765 transcripts, including higher cytochrome P450 and lower glutathione S-transferase, from a de novo assembly tested with EBSeq.

| Fit | Oysters (control v PAH) | Genes at FDR < 0.05 | Also significant in the primary fit |
|---|---:|---:|---:|
| Primary | 6 v 5 | 28 | 28 |
| All libraries | 6 v 6 | 27 | 18 |
| Lane blocked | 6 v 5 | 48 | 3 |
| On the *S. glomerata* genome | 6 v 5 | 13 | 6 |
| Leaving out one oyster | 5 v 5 or 6 v 4 | 26-57 | 14-23 |

## Checks on the data

- **Labels:** the ERCC spike-in mix matches the recorded treatment in all 12 libraries.
- **Individuals:** expressed SNPs show 12 distinct oysters.
- **Exposure:** the authors measured both hydrocarbons in the tissues of PAH oysters and neither above quantitation in controls.
- **Outlier:** PAH499 is left out because its median correlation with the other libraries (0.860) is below AREE's cut-off (0.874). Keeping it does not change the conclusion.

## Limits

- This is not evidence that PAH has no effect. Wild oysters differ strongly from one another, and five or six per group can only show large, consistent changes.
- Only one sequencing lane holds both treatments, so lane and treatment are partly confounded.
- Oysters ate clean flour for at least 8 h before sampling, so short-lived responses may have faded.

## Files

- `label_check.tsv`, `significant_genes.tsv`: shuffled labels, filters and left-out oysters, and the 28 genes with normalized counts per oyster (`scripts/check_prjna281433_labels.R`).
- `ercc_label_check.tsv`: spike-in check (`scripts/check_prjna281433_ercc.py`).
- `refseq_gene_annotations.tsv`: *S. cuccullata* annotations of the genes in the record.
