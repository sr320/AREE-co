# PRJNA851736: Mediterranean mussel digestive gland after carbamazepine, valsartan and both

Mezzelani et al. 2023 (Sci Total Environ 860:160465, doi:10.1016/j.scitotenv.2022.160465, PMID 36427727), Ancona.

**Design**
- **Exposure:** mussels from a central Adriatic farm were held in duplicate 20 L tanks per treatment (60 mussels each) at 23 C. They received 0.5 ug/L carbamazepine, valsartan or both for 14 days, followed by 14 days of depuration.
- **Libraries:** each is RNA from a pool of 3 digestive glands, with 5 pools per group and day. Mussels of the two tanks were mixed before pooling.
- **Sequencing:** QuantSeq 3' FWD on a NovaSeq 6000, single-end 75 bp.

Three records, each the end-of-exposure (day 14) treatment against day-14 controls. The records share controls, so they form one dependence group, `PRJNA851736_ancona_carbamazepine_valsartan`.

| Record | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles | Kept with mapping rate as a covariate |
|---|---:|---:|---:|---|---:|
| `MGAL_CBZ_D14_RNASEQ_PRJNA851736` | 74 | 27 | 47 | 1-73 (median 17) | 54% |
| `MGAL_VALSARTAN_D14_RNASEQ_PRJNA851736` | 34 | 21 | 13 | 2-50 (median 27) | 88% |
| `MGAL_CBZ_VALSARTAN_D14_RNASEQ_PRJNA851736` | 52 | 39 | 13 | 1-62 (median 15) | 96% |

All fits are 5 v 5, `~ condition`, run with `--tag-seq=yes`: Salmon `--noLengthCorrection` and DESeq2 without a transcript-length offset (`scripts/run_mgal_toxicant_deseq2.sh`).

- **Calibration:** carbamazepine is just above every shuffle; valsartan and the mixture lie within the shuffle range. Leave-one-out refits keep every significant gene's direction.
- **Outliers:** ctl_d14_62 fails AREE's outlier rule in all three fits. carbamazepine_d14_71, carbamazepine_d14_74, mix_d14_91 and valsartan_d14_84 fail it in one fit each. None is left out.
- **Mapping:** 35.6-51.3% of reads map, the highest of the tag-seq projects.
- **Identity:** pairwise expressed-SNP distances run from 0.172 to 0.410 across all 40 pools, with no pair near the 0.04-0.10 seen for one animal sequenced twice. So no pool is repeated (`genotype_check.txt`).
- **Recovery fits:** the day-28 fits (after depuration) stay here and are not recorded: carbamazepine 20 genes, valsartan 44 and mixture 27, all within their shuffle ranges.

Files: `salmon_qc.tsv`, `sensitivity.txt`, `genotype_check.txt`, `refseq_gene_annotations.tsv`.
