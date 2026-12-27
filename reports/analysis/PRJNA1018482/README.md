# PRJNA1018482: Mediterranean mussel digestive gland after four pharmaceuticals and their mixture

Bernardini et al. 2025 (Aquat Toxicol 279:107255, doi:10.1016/j.aquatox.2025.107255, PMID 39904231), Ancona and Padova.

**Design**
- **Exposure:** mussels from a Senigallia farm were held one 17 L tank per treatment (60 mussels each) at 18 C. They received 1 ug/L gemfibrozil, metformin, ramipril or venlafaxine, or all four at 1 ug/L each, for 30 days, followed by 14 days of depuration.
- **Libraries:** each is RNA from a pool of 3 digestive glands. The paper sampled 5 pools per group and day.
- **Sequencing:** QuantSeq 3' FWD on a NovaSeq 6000, single-end 75 bp.

In the SRA metadata, pools 1-4 of each group are dated at day 30 and pools 6-10 at day 44. Pool 5 of each group carries a date that does not resolve its day, so it is left out. The day-30 fits are therefore 4 v 4.

Five records, each the end-of-exposure (day 30) treatment against day-30 controls. The records share controls, so they form one dependence group, `PRJNA1018482_ancona_four_pharmaceuticals`.

| Record | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles | Kept with mapping rate as a covariate |
|---|---:|---:|---:|---|---:|
| `MGAL_GEMFIBROZIL_D30_RNASEQ_PRJNA1018482` | 34 | 8 | 26 | 0-21 (median 8) | 85% |
| `MGAL_METFORMIN_D30_RNASEQ_PRJNA1018482` | 86 | 53 | 33 | 0-33 (median 12) | 50% |
| `MGAL_RAMIPRIL_D30_RNASEQ_PRJNA1018482` | 88 | 50 | 38 | 3-283 (median 19) | 97% |
| `MGAL_VENLAFAXINE_D30_RNASEQ_PRJNA1018482` | 41 | 29 | 12 | 6-46 (median 15) | 88% |
| `MGAL_FOUR_PHARMA_MIX_D30_RNASEQ_PRJNA1018482` | 79 | 39 | 40 | 1-219 (median 11) | 47% |

All fits are 4 v 4, `~ condition`, run with `--tag-seq=yes` (`scripts/run_mgal_toxicant_deseq2.sh`).

- **One tank per treatment:** treatment and tank are confounded.
- **Calibration:** gemfibrozil and metformin are above every shuffle. With mapping rate as a covariate, gemfibrozil keeps 85% of its genes and metformin half. The other three lie within the shuffle range.
- **Mapping:** 5.7-38.7% of reads map (0.3-2.6 M per library).
- **Outliers:** one treated pool per fit fails AREE's outlier rule within its group: gemfibrozil_d30_2, metformin_d30_1, mix_d30_2, ramipril_d30_4 or venlafaxine_d30_4. None is left out.
- **Identity:** pairwise expressed SNPs (`genotype_check.txt`) show no repeated pool among the day-30 libraries used. Their nearest pairs differ by 0.166 or more, against 0.04-0.10 for one animal sequenced twice. One exception does not enter any fit: ctl_d30_4 matches the left-out control pool 5 (0.098). ctl_d30_1 is too shallow to compare.
- **Recovery fits (day 44):** these stay here and are not recorded. Three day-44 pairs are one pool each: metformin_d44_8 and 9 (0.052), mix_d44_7 and 10 (0.066), and ramipril_d44_7 and 9 (0.065). The large day-44 gene counts (metformin 497, venlafaxine 1,083) also track mapping rate, so they should not be read as persistent effects.

Files: `salmon_qc.tsv`, `sensitivity.txt`, `genotype_check.txt`, `refseq_gene_annotations.tsv`.
