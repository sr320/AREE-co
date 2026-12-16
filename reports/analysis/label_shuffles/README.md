# Do the contrasts beat shuffled labels?

A list of genes at FDR < 0.05 can arise when a few samples happen to resemble each other. For 15 records with eight or more samples, `scripts/check_label_shuffles.R` refits the record's own model with shuffled treatment labels and counts the significant genes. The true labels are refitted first and must reproduce the count of the saved fit.

| Record | Design | True labels | Shuffled median (largest) | Shuffles with at least as many |
|---|---|---:|---:|---:|
| `PHEL_SSWD_RNASEQ_PRJNA1440140` | 12 v 13 | 8,979 | 1.5 (372) | 0 of 40 |
| `PHEL_SSWD_RNASEQ_PRJNA1195080` | 5 v 6 | 6,746 | 2 (28) | 0 of 40 |
| `OLUR_LOWSALINITY_RNASEQ_PRJNA384801` | 17 v 18 | 5,186 | 0 (53) | 0 of 40 |
| `APLA_CAPTIVITY_RNASEQ_PRJNA821257` | 8 v 11 | 3,737 | 9.5 (383) | 0 of 40 |
| `SGLO_MULTISTRESS_HEMOCYTE_RNASEQ_PRJNA804582` | 6 v 6 | 3,050 | 11.5 (64) | 0 of 82 |
| `APLA_COLDSTARV_TUBEFEET_RNASEQ_PRJNA1416491` | 4 v 4 | 3,023 | 19 (75) | 0 of 18 |
| `APLA_STARVATION_RNASEQ_PRJNA868810` | 6 v 2 | 2,519 | 118 (299) | 0 of 15 |
| `POCH_SSWD_PYLORIC_RNASEQ_PRJNA603587` | 2 v 15 | 1,852 | 5 (259) | 0 of 40 |
| `POCH_SSWD_DERMIS_RNASEQ_PRJNA603587` | 2 v 14 | 1,326 | 3 (253) | 0 of 40 |
| `POCH_HEAT_RNASEQ_PRJNA357374` | 9 pairs | 501 | 0 (21) | 0 of 40 |
| `SGLO_MULTISTRESS_HEART_RNASEQ_PRJNA804582` | 6 v 6 | 263 | 22.5 (58) | 0 of 82 |
| `POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587` | 3 v 14 | 32 | 4 (132) | 7 of 40 |
| `CGIG_TIRELEACHATE_RNASEQ_PRJNA856813` | 6 v 6 | 48 | 14 (182) | 7 of 100 |
| `CGIG_TIREPARTICLE_RNASEQ_PRJNA856813` | 6 v 6 | 8 | 13 (300) | 73 of 100 |
| `POCH_SSWD_RNASEQ_PRJNA934423` | 39 v 51 biopsies | 4 | 5.5 (36) | 24 of 40 |

- **Eleven records beat chance.** No shuffle reaches their true count. For `SGLO_MULTISTRESS_HEMOCYTE_RNASEQ_PRJNA804582` the size of that count still depends on three control libraries (`reports/analysis/PRJNA804582`).
- **`POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587` and `CGIG_TIRELEACHATE_RNASEQ_PRJNA856813` are borderline** and carry the flag `borderline_against_shuffled_labels`.
- **`POCH_SSWD_RNASEQ_PRJNA934423` and `CGIG_TIREPARTICLE_RNASEQ_PRJNA856813` do not beat chance** and carry the flag `not_distinguishable_from_shuffled_labels`.

The tire reads were mapped again for this check. Tire particles gives the published 8 genes; leachate gives 48, including all 46 published ones. The records keep their published values.

## How the labels are shuffled

- Labels move only within the blocks of the model (lane and population, cohort, injection, or animal).
- Shuffles are drawn from the labelings least correlated with the true one, so little of the real effect leaks into the null. The last column is therefore a guide, not an exact p-value.
- For the four records with very uneven groups (starvation and the three PRJNA603587 tissues), the table gives a second null: groups of the smaller size drawn only from the larger group. `summary.tsv` has both.

## Limits

- Beating chance shows that the groups differ, not that the treatment is the cause. Site, season, batch and shared tanks can separate groups too; each record lists its own.
- Shuffling treats samples in a block as interchangeable. One animal gives a library to both tube-foot groups, which is ignored.
- Other records are not covered: with three samples per group there are too few distinct shuffles, and the other *M. gigas* records have no saved fits here. The PRJNA281433 and PRJNA289038 records report their own checks.
