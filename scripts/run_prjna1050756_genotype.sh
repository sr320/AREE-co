#!/bin/bash
# usage: run_prjna1050756_genotype.sh [READ_PAIRS] [DESIGN_SHEET]; the reported run used 2000000 pairs.
# Read pairs per library -> minimap2 on all transcripts -> allele counts on the PRJEB91724 target transcripts.
# minimap2 rather than Salmon keeps memory low while the quantification job runs. Only primary, confidently
# placed reads (MAPQ >= 20) are kept; they get the NH:i:1 tag the pileup script expects.
set -euo pipefail
DATA_ROOT="${DATA_ROOT:?set DATA_ROOT}"; A=$DATA_ROOT/PRJNA1050756; R=$DATA_ROOT/reference/GCF_963676685.1
S="$(cd "$(dirname "$0")" && pwd)/check_replicate_genotypes.py"
G=$A/genotype; N=${1:-4000000}; SHEET=${2:-$A/deseq2_samplesheet.csv}
cp -n $DATA_ROOT/PRJEB91724/genotype/targets.txt $G/targets.txt || true
tail -n +2 "$SHEET" | while IFS=, read -r s _ _ run _; do
  [ -s $G/$s.npz ] && continue
  [ -s $A/sra/$run.sra ] || { echo "skip $s: no archive"; continue; }
  fastq-dump -X $N --split-spot --stdout $A/sra/$run.sra 2>>$G/dump.log </dev/null \
   | minimap2 -t 3 -ax sr --secondary=no $R/rna.fna.gz - 2>$G/minimap2.log \
   | awk -F'\t' '/^@/{next} $5>=20{print $0"\tNH:i:1"}' \
   | python $S pileup --targets $G/targets.txt --transcripts $R/rna.fna.gz --output $G/$s.part.npz
  mv $G/$s.part.npz $G/$s.npz; echo "$(date +%T) done $s"
done
echo finished
