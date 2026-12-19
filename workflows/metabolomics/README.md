# Metabolomics Differential Pipeline

Nextflow DSL2 workflow applying Probabilistic Quotient Normalization (PQN), `log2` transformation, empirical-Bayes moderated linear modeling (`limma`), and Wilcoxon rank-sum side checks, exporting AREE-validated metabolite evidence (`higher` / `lower`).

## Detection filtering

A zero intensity is treated as not detected and left missing for that sample, so it enters neither the normalization nor the model. A metabolite is tested when it is detected in at least `--min_samples` samples (default 3) overall and at least `--min_per_group` (default 2) in each condition. The result table reports the detected sample counts as `n_reference` and `n_test`.

## Quick Test

```bash
python3 workflows/metabolomics/tests/make_test_data.py --output /tmp/aree_metab_test
nextflow run workflows/metabolomics/main.nf -profile test \
  --study_id SYNTH_METAB_TEST \
  --abundance_table /tmp/aree_metab_test/metabolomics_abundance.tsv \
  --design /tmp/aree_metab_test/design.csv \
  --test_level heat --reference_level control \
  --reference_release synthetic_test_release \
  --outdir /tmp/aree_metab_out
```
