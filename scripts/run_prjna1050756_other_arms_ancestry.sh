#!/usr/bin/env bash
# Expressed-SNP ancestry check for the 46 PRJNA1050756 libraries quantified by run_prjna1050756_other_arms.sh.
# Each 1M-pair subsample is mapped with Salmon --writeMappings and piled up over well-expressed single-isoform
# target transcripts chosen from the full Salmon output; scripts/check_prjna1369971_ancestry.py then reports
# fixed non-reference and heterozygous site rates and a PCA, where M. trossulus or hybrid mussels stand out.
# usage: run_prjna1050756_other_arms_ancestry.sh ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]
set -euo pipefail
ANALYSIS_ROOT=${1:?usage: run_prjna1050756_other_arms_ancestry.sh ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]}
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_963676685.1"}
GENO="$ANALYSIS_ROOT/genotype"; mkdir -p "$GENO"
[[ -s "$GENO/targets.txt" ]] || python "$SCRIPT_DIR/check_replicate_genotypes.py" targets --quant-dir "$ANALYSIS_ROOT/salmon" \
  --tx2gene "$REFERENCE_DIR/tx2gene.tsv" --output "$GENO/targets.txt"
for r1 in "$ANALYSIS_ROOT"/subsample/*_1.fq.gz; do
  sample=$(basename "$r1" _1.fq.gz)
  [[ -s "$GENO/$sample.npz" ]] && continue
  salmon quant -i "$REFERENCE_DIR/salmon_index_decoy" -l A -p "$THREADS" -1 "$r1" -2 "${r1%_1.fq.gz}_2.fq.gz" \
    --writeMappings="$GENO/sub.sam" -o "$GENO/sub_quant" 2>/dev/null
  python "$SCRIPT_DIR/check_replicate_genotypes.py" pileup --targets "$GENO/targets.txt" \
    --transcripts "$REFERENCE_DIR/rna.fna.gz" --output "$GENO/$sample.part.npz" < "$GENO/sub.sam"
  mv "$GENO/$sample.part.npz" "$GENO/$sample.npz"; rm -rf "$GENO/sub.sam" "$GENO/sub_quant"
done
python "$SCRIPT_DIR/check_prjna1369971_ancestry.py" "$GENO" "$REFERENCE_DIR/rna.fna.gz" | tee "$ANALYSIS_ROOT/ancestry_other_arms.txt"
