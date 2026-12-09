#!/usr/bin/env bash
# Quantify the 50 PRJNA603587 Pisaster ochraceus libraries (dermis, pyloric caecum and tube feet
# from wild-collected stars scored asymptomatic or symptomatic for sea star wasting) against the
# AUGUSTUS-model reference for GCA_010994315.2 built by scripts/prepare_poch_augustus_reference.py,
# then fit symptomatic versus asymptomatic within each tissue.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCA_010994315.2"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
DESIGN_SHEET="$ANALYSIS_ROOT/deseq2_samplesheet_all.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
GENTROME="$REFERENCE_DIR/gentrome.fa.gz"
DECOYS="$REFERENCE_DIR/decoys.txt"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$DESIGN_SHEET" "$TX2GENE" "$GENTROME" "$DECOYS"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

mkdir -p "$QUANT_DIR" "$RESULTS_DIR"
if [[ ! -s "$SALMON_INDEX/versionInfo.json" && ! -s "$SALMON_INDEX/info.json" ]]; then
  salmon index --transcripts "$GENTROME" --decoys "$DECOYS" --keepDuplicates \
    --index "$SALMON_INDEX" --threads "$THREADS"
fi

tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  for fastq_path in "$fastq_1" "$fastq_2"; do
    [[ -s "$fastq_path" ]] || { echo "missing FASTQ: $fastq_path" >&2; exit 1; }
  done
  sample_quant="$QUANT_DIR/$sample"
  if [[ -s "$sample_quant/quant.sf" && -s "$sample_quant/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$sample_quant/aux_info/meta_info.json"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$fastq_1" --mates2 "$fastq_2" \
    --threads "$THREADS" --seqBias --gcBias --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$DESIGN_SHEET" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# Symptomatic against asymptomatic within each tissue, every library kept (see
# prepare_prjna603587_fastqs.py). Symptomatic libraries come from only three animals (two in dermis
# and pyloric caecum, three in tube feet), each confounded with its own site and sequencing batch; each
# tissue is its own AREE record (scripts/prepare_prjna603587_evidence.py). M0D055239A gives one asymptomatic and one symptomatic tube-foot library.
for tissue in dermis pyloric_caecum tube_feet; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet_${tissue}.csv" \
    "$TX2GENE" "$RESULTS_DIR/${tissue}_wasting" --reference=asymptomatic --test=symptomatic \
    --replicates=0 "--ma-title=Wasting-symptomatic versus asymptomatic, ${tissue//_/ }"
done
