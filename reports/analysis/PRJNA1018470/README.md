# PRJNA1018470: Mediterranean mussel digestive gland after cocaine and caffeine: held

Monticelli et al. 2025 (Aquat Toxicol 286:107458, doi:10.1016/j.aquatox.2025.107458, PMID 40543326). Mussels were exposed in duplicate 15 L tanks at 18 C to 0.5 ug/L cocaine, caffeine or both for 28 days, then recovered for 14 days. The digestive gland of 4 single mussels per group and time point (2 per tank) was sequenced with QuantSeq 3' FWD on a NovaSeq 6000, single-end 75 bp, giving 32 libraries.

**AREE does not record this study.** The libraries were quantified and fitted like the other tag-seq projects (`scripts/run_mgal_toxicant_salmon.sh`, `scripts/run_mgal_toxicant_deseq2.sh`). But expressed SNPs show that some libraries labelled as different mussels are one animal.

## Sample identity

Every library should be a different mussel. Expressed-SNP allele frequencies are in `genotype_check.txt` (1M reads per library, `scripts/run_mgal_toxicant_genotype.sh`, then `check_replicate_genotypes.py compare --pairwise --min-libraries 8 --nearest 2`). Pairs of libraries differ by a median of 0.33. One animal sequenced twice differs by 0.04-0.10, as the tissue pairs of PRJNA1018444 show.

| Libraries | SNP distance | Expression correlation | Reading |
|---|---:|---:|---|
| **cocaine_d28_1 and ctl_d28_2** | 0.061 | 0.964 (others at most 0.863) | **same RNA, labelled cocaine and control** |
| **cocaine_d28_3 and ctl_d28_4** | 0.050 | 0.959 (others at most 0.841) | **same RNA, labelled cocaine and control** |
| cocaine_d42_2 and cocaine_d42_4 | 0.072 | 0.931 (others at most 0.853) | one mussel counted twice |
| caffeine_d42_4 and mix_d42_1 | 0.094 | not in one fit | one mussel labelled caffeine and mixture |

Two of the four day-28 cocaine libraries are copies of two control libraries. The data cannot show which label is right:
- If the control labels are right, the cocaine group holds only 2 distinct exposed mussels.
- If the cocaine labels are right, the controls shared by all three day-28 contrasts hold 2 cocaine mussels.

Either way the day-28 contrasts are compromised. This fits the cocaine contrast finding only 3 genes.

## Fits kept for reference

Each treatment against controls of the same day, 4 v 4, `~ condition`, `--tag-seq=yes`. Checks are from `scripts/check_mgal_toxicant_sensitivity.R` (`sensitivity.txt`). None is harmonized or used.

| Fit | Genes at FDR < 0.05 | 20 label shuffles (median) | Kept with mapping rate as a covariate |
|---|---:|---|---:|
| cocaine_d28 | 3 | 0-777 (31) | 100% |
| caffeine_d28 | 19 | 11-242 (45) | 95% |
| mix_d28 | 75 | 12-229 (41) | 27% |
| cocaine_d42 | 324 | 2-123 (38) | 29% |
| caffeine_d42 | 133 | 19-266 (31) | 80% |
| mix_d42 | 499 | 9-145 (31) | 4% |

The authors report 2, 61 and 45 genes changed at day 28 (cocaine, caffeine, mixture), against a de novo transcriptome. Mapping: 21.1-41.1% of reads, 1.3-3.2 M per library (`salmon_qc.tsv`).

## What would resolve it

The authors' sample sheet, or a statement of which libraries were duplicated or swapped, would let the libraries be relabelled. Until then the study is held.

Files: `genotype_check.txt`, `salmon_qc.tsv`, `sensitivity.txt`.
