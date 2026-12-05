#!/usr/bin/env bash
# Quantify the 42 PRJNA821257 Acanthaster planci coelomocyte libraries (35 bp single-end CEL-Seq2
# 3' tag reads) against the RefSeq crown-of-thorns reference GCF_054643075.1 (RS_2026_08, catalog
# code aplan), built with `aree fetch-reference --reference aplan --include-genome`, then fit each
# captive day against the summer wild animals.
#
# Tag-seq yields one read per transcript whatever its length, so Salmon runs with
# --noLengthCorrection and DESeq2 with --tag-seq=yes (no tximport transcript-length offset).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_054643075.1"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
DESIGN_SHEET="$ANALYSIS_ROOT/deseq2_samplesheet.csv"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$DESIGN_SHEET" "$TX2GENE" "$SALMON_INDEX/info.json"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

mkdir -p "$QUANT_DIR" "$RESULTS_DIR"
tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  [[ -s "$fastq_1" ]] || { echo "missing FASTQ: $fastq_1" >&2; exit 1; }
  sample_quant="$QUANT_DIR/$sample"
  if [[ -s "$sample_quant/quant.sf" && -s "$sample_quant/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$sample_quant/aux_info/meta_info.json"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  salmon quant --index "$SALMON_INDEX" --libType A --unmatedReads "$fastq_1" \
    --threads "$THREADS" --validateMappings --noLengthCorrection --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$DESIGN_SHEET" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# Captive animals at each day against the 13 summer wild animals: the primary fits leave out the QC
# outliers named in prepare_prjna821257_fastqs.py; the *_all_libraries fits keep every library.
for day in 0 15 30; do
  for variant in "" "_all"; do
    output="$RESULTS_DIR/captive_day${day}${variant:+_all_libraries}"
    Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet_captive_day${day}${variant}.csv" \
      "$TX2GENE" "$output" --reference=wild_summer --test="captive_day${day}" --replicates=0 --tag-seq=yes \
      "--ma-title=Captive day ${day} versus wild (summer), coelomocytes"
  done
done
