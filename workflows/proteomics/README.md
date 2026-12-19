# Quantitative Proteomics Pipeline

Nextflow DSL2 workflow normalizing LFQ/TMT protein abundance tables, fitting empirical-Bayes moderated linear models (`limma::eBayes(robust=TRUE)`), and exporting AREE-validated protein evidence (`higher` / `lower`).

## Detection filtering

On raw-scale input a zero abundance is treated as not detected and left missing for that sample; with `--log2_transformed`, only blank or non-finite values are missing (zero and negative log2 values are real measurements). A protein is tested when it is detected in at least `--min_samples` samples (default 3) overall and at least `--min_per_group` (default 2) in each condition. The result table reports the detected sample counts as `n_reference` and `n_test`.

## Quick Test

```bash
python3 workflows/proteomics/tests/make_test_data.py --output /tmp/aree_prot_test
nextflow run workflows/proteomics/main.nf -profile test \
  --study_id SYNTH_PROT_TEST \
  --abundance_table /tmp/aree_prot_test/proteomics_abundance.tsv \
  --design /tmp/aree_prot_test/design.csv \
  --test_level heat --reference_level control \
  --reference_release synthetic_test_release \
  --outdir /tmp/aree_prot_out
```
