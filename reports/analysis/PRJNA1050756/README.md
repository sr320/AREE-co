# PRJNA1050756: blue mussel gill, 25 v 20 °C on the day of reaching target

Primary fit: `~ source + condition`, 12 v 12 libraries (`scripts/run_prjna1050756_deseq2.sh`). T2 (34 days) and 30 °C libraries are not analysed here.

| Fit | Mussels | Genes at FDR < 0.05 | Higher at 25 °C | Lower at 25 °C |
|---|---|---:|---:|---:|
| Both sources | 12 v 12 | 2,404 | 1,215 | 1,189 |
| Nova Scotia | 6 v 6 | 487 | 276 | 211 |
| Nova Scotia without S24 | 6 v 5 | 379 | 214 | 165 |
| Prince Edward Island | 6 v 6 | 1,479 | 677 | 802 |

- **Signal:** endoplasmic reticulum chaperones and their partners rise about fourfold (BiP, calreticulin, PDI-A3, MANF, SIL1, DNAJB11). Two tubulin genes are among the strongest decreases.
- **Shuffled labels:** 6-42 genes in 30 shuffles balanced within source.
- **Leave one library out:** 2,039-2,442 genes; every gene of the primary list keeps its direction.
- **Source × temperature:** 75 genes.
- **Mapping rate** is higher at 25 °C. With it in the model 1,267 genes are significant; 35% of the primary list stays significant and 99.8% keeps its direction. It is correlated with temperature, so a technical contribution can be neither shown nor excluded.
- **Tanks:** each of the 12 tanks gave two libraries, one per source. Tank labels are not published, so the pooled fit cannot model this; the single-source fits avoid it.
- **Not interpretable as a fold change:** GeneID 139523464 (perivitellin-2 67 kDa subunit-like, log2 change -26) is detected in 7 of 12 mussels at 20 °C and none at 25 °C.

Files: `salmon_qc_T1.tsv` (mapping), `sensitivity_T1.txt` (refits), `ancestry.txt` (expressed-SNP distances beside the PRJEB91724 hybrids), `refseq_gene_annotations.tsv`.

Cross-study comparison with the other blue mussel heat record: `reports/analysis/medu_heat_cross_study/` (99.2% of 740 genes significant in both 25 v 20 °C T1 contrasts move the same way).
