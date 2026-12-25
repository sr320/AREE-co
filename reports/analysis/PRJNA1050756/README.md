# PRJNA1050756: blue mussel gill heat responses

Three records come from this experiment:

| Record | Contrast | Mussels | Genes at FDR < 0.05 |
|---|---|---|---:|
| `MEDU_HEAT_RNASEQ_PRJNA1050756` | 25 v 20 °C on the day of reaching target (T1) | 12 v 12 | 2,404 |
| `MEDU_HEAT_34D_RNASEQ_PRJNA1050756` | 25 v 20 °C after 34 days (T2) | 12 v 10 | 3,525 |
| `MEDU_HEAT_30C_RNASEQ_PRJNA1050756` | 30 v 20 °C on the day of reaching target (T1) | 11 v 12 | 15,501 |

The 30 °C record uses the same 20 °C libraries as the T1 25 °C record. All three fits are `~ source + condition`.

## T1, 25 v 20 °C

Fit: `scripts/run_prjna1050756_deseq2.sh` (Salmon 2.8.0).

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

Files: `salmon_qc_T1.tsv` (mapping), `sensitivity_T1.txt` (refits), `ancestry.txt` (expressed-SNP distances beside the PRJEB91724 hybrids).

## T2 and 30 °C

`scripts/run_prjna1050756_other_arms.sh` fetched, quantified and deleted the 23 T2 libraries, the 11 at 30 °C and the 12 T1 20 °C controls, one at a time, with Salmon 2.3.4 against the current build of the decoy index. The 12 20 °C libraries agree with the earlier 2.8.0 run to within 0.004 percentage points of mapping rate. Fits: `scripts/run_prjna1050756_other_arms_deseq2.sh`.

| Fit | Mussels | Genes at FDR < 0.05 | Higher at the warmer temperature | Lower |
|---|---|---:|---:|---:|
| T2, both sources, without S49 (record) | 12 v 10 | 3,525 | 1,588 | 1,937 |
| T2, both sources, with S49 | 12 v 11 | 3,638 | 1,587 | 2,051 |
| T2, Nova Scotia without S49 | 6 v 4 | 1,503 | 735 | 768 |
| T2, Prince Edward Island | 6 v 6 | 1,493 | 685 | 808 |
| 30 °C, both sources (record) | 11 v 12 | 15,501 | 7,251 | 8,250 |
| 30 °C, Nova Scotia | 6 v 6 | 11,635 | 5,689 | 5,946 |
| 30 °C, Prince Edward Island | 5 v 6 | 11,193 | 5,470 | 5,723 |

**T2 (34 days at 25 °C)**

- **NS20T2_S49 is left out.** It fails the outlier rule (0.854 against 0.880). In the expressed-SNP check it has twice the fixed non-reference sites of any other library (0.0074 against at most 0.0040), with normal heterozygosity. That fits a mussel of another lineage better than a hybrid.
- **Mapping rate is strongly confounded with temperature** (r = 0.81). With it in the model 523 genes are significant, 9.8% of the record's list stays significant and 96.4% keeps its direction. Ribosomal RNA is 0.3-3.7% of reads and does not explain the gap.
- **Robustness:**
  - Shuffled labels give 12-83 genes.
  - Leave-one-out refits give 2,905-3,731 genes, and every gene keeps its direction.
  - Source × temperature: 203 genes.
  - Between sources, 278 of 280 genes significant in both agree.
- **Signal:** the endoplasmic reticulum response persists, but unevenly against T1:
  - one BiP copy stays at its T1 level (2.9 log2);
  - the other BiP copy falls from 2.1 to 1.0 log2, and calreticulin from 2.2 to 1.3;
  - a small heat shock protein (GeneID 139513142) rises only at T2 (1.5 log2).
- **Not fold changes:** the 9 significant genes beyond 8 log2 are on or off in individual mussels in both groups. For example, GeneID 139504776 (log2 change -9.9) is expressed in 4 of 10 mussels at 20 °C and 2 of 12 at 25 °C. This is typical of the presence-absence gene variation of *Mytilus* genomes.
- **Against T1:** Spearman 0.30. 761 of the 767 genes significant in both have the same direction.

**30 °C (T1)**

- **Size of the response:** 15,501 genes change. Over all 23 libraries the outlier rule flags nine 30 °C libraries as a group, but within each temperature it flags none.
- **Signal:** 72 HSP70-family genes are significant, with the largest up to 6.3 log2 higher, so the classic heat shock response is under way. BiP and calreticulin rise about 4-5 log2.
- **Robustness:**
  - Shuffled labels give 7-48 genes.
  - Leave-one-out refits give 15,167-15,494 genes.
  - The mapping-rate covariate keeps 96.3% of the list (r = -0.19).
  - Between sources, 8,610 of 8,629 genes significant in both agree.
- **Against the 25 °C T1 response:** Spearman 0.41. 1,749 of the 1,911 genes significant in both have the same direction.
- **Fold-change caution:** 79 significant genes change by more than 8 log2. The largest, GeneID 139506177 (26.3 log2), is silent in all 12 mussels at 20 °C and expressed in 5 of 11 at 30 °C, so it should not be read as a fold change.

Files: `salmon_qc_other_arms.tsv`, `sensitivity_T2_both.txt`, `sensitivity_T2_both_without_S49.txt`, `sensitivity_T1_30_both.txt`, `ancestry_other_arms.txt` (46 libraries; target transcripts chosen from these libraries, so not comparable with `ancestry.txt`). `refseq_gene_annotations.tsv` covers the genes of all three records.

Cross-study comparison with the other blue mussel heat record: `reports/analysis/medu_heat_cross_study/` (99.2% of 740 genes significant in both 25 v 20 °C T1 contrasts move the same way).
