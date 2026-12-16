# Sydney rock oysters after one week of low salinity, heat or both

PRJNA289038 (Ertl et al. 2019, doi:10.1016/j.margen.2018.10.003): wild adult *Saccostrea glomerata*, six oysters per group, one tissue pool (gill, mantle, adductor, digestive gland) per oyster. Reads are quantified against the sister species *S. cuccullata* (`scripts/run_prjna289038_salmon.sh`).

## Findings

| Treatment v 22 °C, 33 ppt | Deaths | Genes at FDR < 0.05 (higher / lower) | 20 shuffled labelings, median (range) | Lane blocked | On the *S. glomerata* genome |
|---|---:|---:|---:|---:|---:|
| 22 °C, 10 ppt | 7.7% | 1,086 (300 / 786) | 10 (2-60) | 1,704 | 1,010 |
| 30 °C, 33 ppt | 0% | 715 (258 / 457) | 6.5 (1-63) | 791 | 685 |
| 30 °C, 15 ppt | 30.8% | 3,212 (1,414 / 1,798) | 8.5 (2-92) | 936 | 2,973 |

1. **Each treatment changes expression, and the combination changes most.** At least 99% of significant genes keep their direction in every alternative fit, and all of them do when any one oyster is left out. The lane-blocked count for the combination is lower because two lanes hold none of its oysters.
2. **The three gene lists overlap, but mostly cannot be told apart from chance.** 55 genes are significant in all three and 52 agree in direction, yet the treatments share six controls. When the controls are split between treatments, fold changes correlate at 0.02 (low salinity v heat), 0.02 (low salinity v both) and 0.18 (heat v both), against 0.41, 0.35 and 0.56 with shared controls.
3. **No shared low-salinity response with the Olympia oyster is detected.** Of 221 genes significant here at 10 ppt and in *Ostrea lurida* at 5 ppt, 38 change in the same direction. That looks like reversal, but genes are not independent: relabeling the 12 oysters in all 924 ways gives a genome-wide correlation as strong as the observed one (Spearman -0.19) 21% of the time. Sign errors, gene length, GC content and expression level do not explain it. The two studies also differ in salinity, duration, tissue and reference.

## Limits

- Two oysters per group came from each 10 L container, and which ones is not public, so p-values may be too small.
- Only survivors were sequenced.
- The combination used 15 ppt, not 10 ppt, so heat-by-salinity interaction cannot be tested.

## Files

- `treatment_pairs.tsv`, `olurida_comparison.tsv`, `olurida_opposed_genes.tsv`: written by `scripts/compare_prjna289038_responses.py`.
- `refseq_gene_annotations.tsv`: *S. cuccullata* annotations of the genes in the three records.
