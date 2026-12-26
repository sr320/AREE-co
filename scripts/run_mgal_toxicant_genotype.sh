#!/usr/bin/env bash
# Expressed-SNP check that each M. galloprovincialis toxicant library is a distinct mussel or pool.
# Each 1M-read (or 1M-pair) subsample written by run_mgal_toxicant_salmon.sh is mapped with Salmon
# --writeMappings and piled up over well-expressed single-isoform transcripts chosen from that study's full
# Salmon output; check_replicate_genotypes.py compare then reports allele-frequency distances within and
# between groups against a same-RNA simulation, and --pairwise flags any library nearest one from another group.
# Pools (PRJNA611904 pools 5 mussels) average genotypes, so their distances are smaller than single mussels'.
# usage: run_mgal_toxicant_genotype.sh STUDY_ROOT [THREADS] [REFERENCE_DIR]
set -euo pipefail
ROOT=${1:?usage: run_mgal_toxicant_genotype.sh STUDY_ROOT [THREADS] [REFERENCE_DIR]}
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_965363235.1"}
GENO="$ROOT/genotype"; mkdir -p "$GENO"
[[ -s "$GENO/targets.txt" ]] || python "$SCRIPT_DIR/check_replicate_genotypes.py" targets --quant-dir "$ROOT/salmon" \
  --tx2gene "$REFERENCE_DIR/tx2gene.tsv" --output "$GENO/targets.txt"
for r1 in "$ROOT"/subsample/*_1.fq.gz; do
  sample=$(basename "$r1" _1.fq.gz)
  [[ -s "$GENO/$sample.npz" ]] && continue
  if [[ -s "${r1%_1.fq.gz}_2.fq.gz" ]]; then reads=(-1 "$r1" -2 "${r1%_1.fq.gz}_2.fq.gz"); else reads=(-r "$r1"); fi
  salmon quant -i "$REFERENCE_DIR/salmon_index_decoy" -l A -p "$THREADS" "${reads[@]}" \
    --writeMappings="$GENO/sub.sam" -o "$GENO/sub_quant" 2>/dev/null
  python "$SCRIPT_DIR/check_replicate_genotypes.py" pileup --targets "$GENO/targets.txt" \
    --transcripts "$REFERENCE_DIR/rna.fna.gz" --output "$GENO/$sample.part.npz" < "$GENO/sub.sam"
  mv "$GENO/$sample.part.npz" "$GENO/$sample.npz"; rm -rf "$GENO/sub.sam" "$GENO/sub_quant"
done
{
  python "$SCRIPT_DIR/check_replicate_genotypes.py" compare "$GENO"/*.npz
  echo
  python "$SCRIPT_DIR/check_replicate_genotypes.py" compare --pairwise "$GENO"/*.npz
} | tee "$ROOT/genotype_check.txt"
