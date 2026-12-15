# Do three Olympia oyster populations respond differently to low salinity?

PRJNA384801 (Maynard et al. 2018, doi:10.1111/mec.14863): whole F2 oysters from Loch Lomond (LL), Oyster Point (OP) and Marshall (MA), at 5 ppt or about 34 ppt. Loch Lomond is the tolerant population: the same group's [SICB abstract](https://sicb.org/?p=14982) reports higher survival there in a freshwater challenge than in the other two.

Model: `~ lane + population + condition + population:condition`, 35 oysters, 14,255 tested genes measured in all six population x salinity cells (`scripts/run_prjna384801_population_deseq2.R`, summarized by `scripts/summarize_prjna384801_populations.py`).

## Findings

Genes at FDR < 0.05 whose response to 5 ppt differs:

| Comparison | Primary (35 oysters) | Deep libraries only (22) |
|---|---:|---:|
| Any population (likelihood ratio) | 272 | 150 |
| LL v OP | 13 | 10 |
| LL v MA | 293 | 162 |
| OP v MA | 142 | 82 |
| LL v mean of the others | 75 | 24 |
| MA v mean of the others | 330 | 241 |

1. **The response is mostly shared, and Marshall is the one that differs.** Among genes that respond in one of the other populations, Marshall's mean fold change is about 25-40% smaller. The tolerant population and Oyster Point, both from San Francisco Bay, respond almost alike.
2. **The differences are stable.** Every gene in the LL and MA lists that can be tested without the shallow libraries keeps its direction, and at least 96% stay at nominal p < 0.05, although fewer pass FDR with 22 oysters.
3. **Ciliary genes partly match the paper.** The abstract reports ciliary-activity transcripts higher in the tolerant population at low salinity. Scored once per oyster, 118 ciliary genes hold steady in LL and fall in the other two (difference in response p = 0.002; 0.03 in the deep libraries). But LL starts lower at 33 ppt (p = 0.0007) and is not clearly higher at 5 ppt (p = 0.26). The score also follows germline-related genes (r = 0.83), and the difference is borderline once those are accounted for (p = 0.05), so sperm or tissue composition may contribute.
4. **Apoptosis genes as a set do not differ** between LL and the others at either salinity. This does not test the individual transcripts the authors report.

## Limits

- One tolerant population was sampled, so tolerance cannot be separated from anything else particular to Loch Lomond. These results are not a tolerance signature and are not entered as a separate evidence record.
- Groups have 5-6 oysters; differences of modest size would be missed.
- Whole bodies were sequenced, and the paper's full text was not read. The gene sets are keyword searches of *O. edulis* gene names, tested without correction for the number of sets.

## Files

- `population_contrasts.tsv`: significant genes per contrast in the primary, all-libraries and deep-libraries fits.
- `population_response_genes.tsv`: genes whose response in one population differs from the mean of the other two, with log2 fold changes.
- `population_gene_sets.tsv`: gene-set tests with the oyster as the unit.
- `refseq_gene_annotations.tsv`: *O. edulis* annotations of the genes in the harmonized record.
