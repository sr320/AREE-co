# PRJNA1369971: Norwegian blue mussel gill, 25 v 15 °C

Primary fit: `~ block + condition`, block = source x time point, 20 v 20 libraries (`scripts/run_prjna1369971_deseq2.sh`). Positive effects are higher at 25 °C.

| Fit | Mussels | Genes at FDR < 0.05 | Higher at 25 °C | Lower at 25 °C | Primary genes in the same direction |
|---|---|---:|---:|---:|---:|
| Primary, all blocks | 20 v 20 | 6,421 | 3,079 | 3,342 | — |
| T1 (about 3 days at 25 °C) | 10 v 10 | 4,048 | 2,053 | 1,995 | 99.3% |
| T2 (about 34 days at 25 °C) | 10 v 10 | 3,801 | 1,785 | 2,016 | 99.4% |
| Austevoll T1 | 5 v 5 | 1,731 | 769 | 962 | 97.0% |
| Austevoll T2 | 5 v 5 | 950 | 424 | 526 | 97.4% |
| Innerpollen T1 | 5 v 5 | 2,103 | 1,131 | 972 | 95.0% |
| Innerpollen T2 | 5 v 5 | 2,072 | 1,020 | 1,052 | 96.1% |
| Without the three possible hybrids | 18 v 19 | 6,097 | 2,916 | 3,181 | 100% |
| 25 v 20 °C (secondary arm) | 20 v 21 | 4,584 | 2,183 | 2,401 | 97.4% |
| 25 v 20 °C at T1 (for the cross-study comparison) | 10 v 11 | 2,131 | 1,145 | 986 | — |

- **Signal:** endoplasmic reticulum chaperones rise (BiP log2 +1.57, SIL1 +1.72) and tubulins, splicing factors and nucleolin fall, as in PRJNA1050756.
- **Shuffled labels:** 14-51 genes in 30 shuffles within block, against 6,421.
- **Leave one library out:** 6,120-6,592 genes; every primary gene keeps its direction.
- **Interactions:** time x temperature 415 genes, source x temperature 62.
- **Mapping rate** is higher at 25 °C (r = 0.50). With it in the model 4,742 genes are significant; 65.4% of the primary list stays significant and 99.9% keeps its direction.
- **Outlier:** AUS25T1_F1_79 fails AREE's rule (median VST correlation 0.879, cut-off 0.885) and is retained; without it 6,225 genes, all primary genes in the same direction.
- **Ancestry** (`ancestry.txt`, expressed SNPs from the 1 M read-pair pilot): 61 distinct mussels. AUS20T1_H2_70, AUS15T2_A3_103, AUS25T1_E5_81 and AUS25T2_C3_127 separate with more fixed non-reference sites and heterozygosity, as expected of hybrids; the last three are in the primary fit and are retained.
- **Strand:** the libraries are unstranded (63.1% mapped as IU against 30.4% ISR and 33.0% ISF on one pilot library).
- **Not modelled:** one header tank per temperature, and holding tank per library is unknown.
- **Not interpretable as fold changes:** 18 significant genes with |log2 change| > 8, detected in some mussels and absent from others.

Files: `salmon_qc.tsv` (all 61 libraries), `sensitivity.txt` (interactions, mapping-rate covariate, leave-one-out, shuffles), `ancestry.txt`, `pilot_*.tsv` (1 M read-pair pilot: library checks, design associations, fit checks, top genes), `refseq_gene_annotations.tsv`.

Cross-study comparison with the other blue mussel heat record: `reports/analysis/medu_heat_cross_study/` (99.2% of 740 genes significant in both 25 v 20 °C T1 contrasts move the same way).
