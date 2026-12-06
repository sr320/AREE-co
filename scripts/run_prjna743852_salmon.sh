#!/usr/bin/env bash
# Quantify the 12 PRJNA743852 Choromytilus chorus whole-larva libraries (6 control, 6 at 1000 ppb
# azamethiphos; 3 trochophore and 3 D-larva pools each) against the authors' transcriptome shotgun
# assembly GJJD01, then fit azamethiphos against control with stage as a blocking factor.
# The reference is built by scripts/prepare_ccho_tsa_reference.py: contigs are grouped into genes by
# their best DIAMOND hit in the M. edulis RefSeq proteome, so gene IDs are M. edulis GeneIDs.
# There is no genome, so the Salmon index has no decoys.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GJJD01.1"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
TRANSCRIPTS="$REFERENCE_DIR/transcripts.fa.gz"
SALMON_INDEX="$REFERENCE_DIR/salmon_index"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$ANALYSIS_ROOT/deseq2_samplesheet.csv" "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" \
  "$TX2GENE" "$TRANSCRIPTS"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

mkdir -p "$QUANT_DIR" "$RESULTS_DIR"
if [[ ! -s "$SALMON_INDEX/versionInfo.json" && ! -s "$SALMON_INDEX/info.json" ]]; then
  salmon index --transcripts "$TRANSCRIPTS" --index "$SALMON_INDEX" --threads "$THREADS"
fi

tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  [[ -s "$fastq_1" ]] || { echo "missing FASTQ: $fastq_1" >&2; exit 1; }
  sample_quant="$QUANT_DIR/$sample"
  if [[ -s "$sample_quant/quant.sf" && -s "$sample_quant/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$sample_quant/aux_info/meta_info.json"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  # Single-end reads do not observe fragment lengths, so only sequence bias is corrected.
  salmon quant --index "$SALMON_INDEX" --libType A --unmatedReads "$fastq_1" \
    --threads "$THREADS" --validateMappings --seqBias --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# The primary fit leaves out the QC outliers named in prepare_prjna743852_fastqs.py; the
# azamethiphos_all_libraries fit keeps all 6 v 6.
for variant in "" "_all"; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/azamethiphos${variant:+_all_libraries}" --reference=control --test=azamethiphos_1000ppb \
    --replicates=0 --covariate=stage "--ma-title=1000 ppb azamethiphos versus control, whole larvae (stage-blocked)"
done
