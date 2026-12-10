#!/usr/bin/env bash
# Quantify the 6 PRJNA270176 Pycnopodia helianthoides coelomocyte libraries (one star each;
# injected with the 0.22 um fraction of wasting-star homogenate or the same fraction boiled, sampled
# 9 days later) against the AUGUSTUS-model reference for GCA_032158295.1 built by
# scripts/prepare_phel_augustus_reference.py, then fit exposed against control (~ condition, 3 v 3).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCA_032158295.1"}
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
# Each star is its own tank and library. Collection site is only partly balanced (Langley only
# exposed, Dabob Bay only control), so it is not blocked: with 3 v 3 a site term would leave one
# residual degree of freedom. The primary fit leaves out the QC outliers named in
# prepare_prjna270176_fastqs.py; exposure_all_libraries keeps every library.
for variant in "" "_all"; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/exposure${variant:+_all_libraries}" --reference=control --test=exposed --replicates=0 \
    "--ma-title=Virus-sized wasting-homogenate fraction versus boiled fraction, coelomocytes"
done
