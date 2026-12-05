#!/usr/bin/env bash
# Quantify the 6 PRJNA1437503 Asterias amurensis tube-foot libraries (3 burial, 3 control) against
# the RefSeq northern Pacific seastar reference GCF_032118995.1 (RS_2025_03, catalog code aamur),
# built with `aree fetch-reference --reference aamur --include-genome`, then fit burial against
# control.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_032118995.1"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
GENTROME="$REFERENCE_DIR/gentrome.fa.gz"
DECOYS="$REFERENCE_DIR/decoys.txt"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$ANALYSIS_ROOT/deseq2_samplesheet.csv" "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" \
  "$TX2GENE" "$GENTROME" "$DECOYS"; do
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
    --threads "$THREADS" --validateMappings --seqBias --gcBias --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# The primary fit leaves out the QC outliers named in prepare_prjna1437503_fastqs.py; the
# burial_all_libraries fit keeps all 3 v 3.
for variant in "" "_all"; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/burial${variant:+_all_libraries}" --reference=control --test=burial --replicates=0 \
    "--ma-title=Sediment burial versus control, tube feet"
done
