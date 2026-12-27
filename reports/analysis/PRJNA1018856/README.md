# PRJNA1018856: Mediterranean mussel digestive gland after ibuprofen, paroxetine and both

Mezzelani et al. 2025 (Environ Res 284:122239, doi:10.1016/j.envres.2025.122239, PMID 40602515), Ancona.

**Design**
- **Exposure:** mussels from a Senigallia farm were held one 17 L tank per treatment (60 mussels each) at 18 C. They received 1 ug/L ibuprofen, paroxetine or both for 30 days, followed by 14 days of depuration.
- **Libraries:** each is RNA from a pool of 3 digestive glands, with 5 pools per group and day.
- **Sequencing:** QuantSeq 3' FWD on a NovaSeq 6000, single-end 75 bp.

Three records, each the end-of-exposure (day 30) treatment against day-30 controls. The records share controls, so they form one dependence group, `PRJNA1018856_ancona_ibuprofen_paroxetine`.

| Record | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles | Kept with mapping rate as a covariate |
|---|---:|---:|---:|---|---:|
| `MGAL_IBUPROFEN_D30_RNASEQ_PRJNA1018856` | 26 | 15 | 11 | 0-436 (median 21) | 100% |
| `MGAL_PAROXETINE_D30_RNASEQ_PRJNA1018856` | 27 | 14 | 13 | 1-533 (median 11) | 44% |
| `MGAL_IBUPROFEN_PAROXETINE_D30_RNASEQ_PRJNA1018856` | 755 | 190 | 565 | 0-781 (median 8) | 97% |

All fits are 5 v 5, `~ condition`, run with `--tag-seq=yes` (`scripts/run_mgal_toxicant_deseq2.sh`).

- **One tank per treatment:** treatment and tank are confounded, so any tank difference reads as a treatment effect.
- **Calibration:** no contrast is above every shuffle. The shuffles vary widely (up to 781 genes), because a few libraries differ strongly from the rest, whatever their label. The mixture's 755 genes are far above the shuffle median but not above the shuffle maximum.
- **Mapping:** 3.5-43.6% of reads map (0.2-3.1 M per library). mix_d30_1 has the fewest, at 0.21 M.
- **Outliers:** ctl_d30_3, mix_d30_1, mix_d30_4 and paroxetine_d30_5 fail AREE's outlier rule in at least one fit. None is left out; leave-one-out refits keep every significant gene's direction.
- **Identity:** pairwise expressed SNPs (`genotype_check.txt`) show no repeated pool among the day-30 libraries. Their nearest pairs differ by 0.165 or more, against 0.04-0.10 for one animal sequenced twice. mix_d30_1 and paroxetine_d30_1 are too shallow to compare.
- **Recovery fits (day 44):** these stay here and are not recorded. Two day-44 pairs are one pool each: ctl_d44_1 and ctl_d44_2 (0.086), and ibuprofen_d44_4 and paroxetine_d44_3 (0.057). The day-44 gene counts (ibuprofen 70, paroxetine 753, mixture 502) therefore partly reflect duplicated libraries.

Files: `salmon_qc.tsv`, `sensitivity.txt`, `genotype_check.txt`, `refseq_gene_annotations.tsv`.
