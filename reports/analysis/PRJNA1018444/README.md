# PRJNA1018444: Mediterranean mussel digestive gland and gill after microplastic mixtures: held

Nardi et al. 2026 (J Hazard Mater 517:143740, doi:10.1016/j.jhazmat.2026.143740, PMID 42815362). Mussels from a central Adriatic farm were exposed for 14 days to 1000 items/L of 20-50 um particles in duplicate 15 L tanks (22 mussels each) at 20 C:
- VPM: a virgin plastics mixture.
- EPM: an environmental plastics mixture micronized from stranded litter.
- RTR: trawling rubber.

Digestive gland (dg) and gill (gi) of 4 mussels per group were sequenced as single-end 75 bp QuantSeq 3' libraries (32 libraries).

**AREE does not record this study.** The libraries were quantified and fitted like the other tag-seq projects (`scripts/run_mgal_toxicant_salmon.sh`, `scripts/run_mgal_toxicant_deseq2.sh`). But expressed SNPs show that some libraries are not the mussels their labels say.

## Sample identity

Because both tissues come from each mussel, every gill library should match one digestive gland library of the same group. Expressed-SNP allele frequencies are in `genotype_check.txt` (1M reads per library, `scripts/run_mgal_toxicant_genotype.sh`, then `check_replicate_genotypes.py compare --pairwise --min-libraries 8 --nearest 3`). Libraries from one mussel differ by 0.04-0.10; libraries from different mussels differ by 0.22-0.35.

| Libraries | Distance | Reading |
|---|---:|---|
| ctl_dg_1-4 and ctl_gi_1-4 | 0.051-0.103 | each pair one mussel, as labelled |
| epm_dg_1/epm_gi_2, epm_dg_2/epm_gi_1, epm_dg_3/epm_gi_3 | 0.037-0.054 | one mussel each; replicate numbers differ between tissues |
| rtr_dg_2/rtr_gi_1, rtr_dg_3/rtr_gi_3, rtr_dg_4/rtr_gi_4 | 0.040-0.062 | one mussel each |
| vpm_dg_4/vpm_gi_4 | 0.055 | one mussel |
| **vpm_dg_1, vpm_dg_2 and vpm_gi_1** | 0.053-0.058 | **two VPM digestive gland libraries from one mussel**; their expression correlation is 0.960, against at most 0.885 for any other pair |
| **epm_dg_4 and vpm_gi_3** | 0.044 | **one mussel labelled EPM in one tissue and VPM in the other** |
| **rtr_dg_1 and vpm_gi_2** | 0.062 | **one mussel labelled RTR in one tissue and VPM in the other** |
| vpm_dg_3, epm_gi_4, rtr_gi_2 | 0.175-0.328 | no partner in the other tissue |

The data cannot show which label of a crossed pair is wrong. Under either reading, at least one of the VPM, EPM and RTR contrasts in each tissue contains a mussel from another treatment. The VPM digestive gland contrast also has only 3 distinct exposed mussels, one of them counted twice. That contrast is the only one above every label shuffle (143 genes against 0-39), which a duplicated library would inflate.

## Fits kept for reference

The six fits (each mixture against controls of the same tissue, 4 v 4, `~ condition`, `--tag-seq=yes`) are below, with their checks from `scripts/check_mgal_toxicant_sensitivity.R`. They are not harmonized or used.

| Fit | Genes at FDR < 0.05 | 20 label shuffles (median) | Kept with mapping rate as a covariate |
|---|---:|---|---:|
| vpm_dg | 143 | 0-39 (1) | 84% |
| vpm_gi | 30 | 16-68 (33) | 40% |
| epm_dg | 31 | 4-292 (18) | 77% |
| epm_gi | 24 | 16-60 (28) | 71% |
| rtr_dg | 98 | 8-315 (27) | 77% |
| rtr_gi | 50 | 18-51 (30) | 62% |

Mapping: 17.7-42.2% of reads, 1.1-3.1 M per library (`salmon_qc.tsv`).

## What would resolve it

The authors' sample sheet, or a statement of which tubes were swapped, would let the libraries be relabelled. Until then the study is held.

Files: `genotype_check.txt`, `salmon_qc.tsv`, `sensitivity.txt`.
