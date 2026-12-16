# Sydney rock oysters after 3 hours of heat and low salinity

PRJNA804582 (Abramov et al. 2022, doi:10.3389/fendo.2022.891714, hemocytes; 2023, doi:10.3389/fendo.2023.1020368, heart): adult female *Saccostrea glomerata* held for 3 h at 30 °C and 15 ppt, or at 22 °C and 34 ppt. Half of each group was first injected with the peptide TCAP and half with seawater. Each library pools two oysters. Reads are quantified against the sister species *S. cuccullata* (`scripts/run_prjna804582_salmon.sh`), and stress is tested with injection as a block (6 v 6 per tissue).

## Findings

1. **Both tissues respond, and more than chance allows.** Heart has 263 genes at FDR < 0.05 and hemocytes 3,050. The largest of 82 label shuffles gives 58 and 64.
2. **The number of hemocyte genes is not stable.** It depends on which controls are used (next section). The direction of the changes is stable.
3. **The tissues agree where both respond.** All 78 genes significant in both change in the same direction.
4. **Chaperones rise in heart.** Nine of 197 tested heat-shock, DnaJ and BAG genes are higher and none is lower. In hemocytes six of 179 are higher and seven lower.
5. **Hemocytes partly repeat the one-week response; heart does not.** PRJNA289038 applied the same heat and salinity for a week in other oysters and pooled tissues. Of the genes significant in both studies, 511 of 551 agree in direction for hemocytes and 17 of 42 for heart.

| Fit | Heart | Hemocytes |
|---|---:|---:|
| Primary (6 v 6) | 263 | 3,050 |
| On the *S. glomerata* genome | 276 | 2,827 |
| Leaving out one library | 186-698 | 1,714-4,731 |
| Seawater-injected only (3 v 3) | 184 | 190 |
| TCAP-injected only (3 v 3) | 335 | 2,094 |
| TCAP against seawater | 17 | 58 |
| Stress response differs by injection | 49 | 127 |

## The hemocyte controls

Three of the six controls (ASHe1, ATHe1, ATHe2) fail AREE's outlier rule. They are kept because the rule flags half of one treatment group, ASHe1 and ATHe1 correlate with the other controls as well as the unflagged controls do, and dropping them would discard the controls that differ most from stressed oysters.

- Without the three, 209 genes are significant.
- Leaving out each of the 20 possible sets of three controls gives 184 to 6,476 genes. At least 3,046 of the 3,050 primary genes keep their direction every time.
- The three differ from the other controls by 560 genes. The papers record no tank or lane that could explain it.
- ASHe3, one of the other controls, carries about ten times the typical share of reads from heart-enriched genes, which suggests some heart tissue in the sample. Without it, 4,731 genes are significant.

Use the hemocyte record for direction and ranking, not for how many genes respond.

## Checks on the data

- **Labels:** BioSample tissue, condition and injection agree with all 24 sample names.
- **Individuals:** expressed SNPs match each heart library to the hemocyte library of the same name, so the two records share their oysters and are not independent.

## Limits

- Every oyster was injected and spent 10 minutes in air, and no untreated oysters were sequenced.
- Heat and low salinity were applied only together.
- With unknown tanks and lanes, p-values may be too small.

## Files

- `fit_checks.tsv`, `library_checks.tsv`: every refit, and per-library quality measures (`scripts/check_prjna804582_fits.R`).
- `genotype_pairs.tsv`: allele-frequency differences between libraries (`scripts/check_prjna804582_genotypes.py`).
- `prjna289038_comparison.tsv`, `repeated_genes.tsv`: comparison with the one-week study (`scripts/compare_prjna804582_prjna289038.py`).
- `refseq_gene_annotations.tsv`: *S. cuccullata* annotations of the genes in the records.
- Label shuffles are in `reports/analysis/label_shuffles`.
