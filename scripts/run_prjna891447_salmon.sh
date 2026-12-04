#!/usr/bin/env bash
# Quantify the 23 PRJNA891447 Argopecten purpuratus larval libraries against the congeneric
# bay scallop reference A. irradians GCF_041381155.1 (RS_2024_10, catalog code airra), built
# with `aree fetch-reference --reference airra --include-genome`. A. purpuratus has no
# INSDC/RefSeq assembly; about 50% of read pairs map (see the APUR registry limitations).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 4 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [SAMPLESHEET] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SAMPLESHEET=${3:-"$ANALYSIS_ROOT/nfcore_samplesheet.csv"}
REFERENCE_DIR=${4:-"$SCRIPT_DIR/../data/reference/GCF_041381155.1"}
QUANT_DIR="$ANALYSIS_ROOT/salmon"
QC_DIR="$ANALYSIS_ROOT/fastqc"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
DESIGN_SHEET="$ANALYSIS_ROOT/deseq2_samplesheet.csv"
PRIMARY_SHEET="$ANALYSIS_ROOT/deseq2_samplesheet_resistance_0h.csv"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
GENTROME="$REFERENCE_DIR/gentrome.fa.gz"
DECOYS="$REFERENCE_DIR/decoys.txt"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon fastqc Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$DESIGN_SHEET" "$PRIMARY_SHEET" "$TX2GENE" "$GENTROME" "$DECOYS"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

mkdir -p "$QUANT_DIR" "$QC_DIR" "$RESULTS_DIR"
if [[ ! -s "$SALMON_INDEX/versionInfo.json" && ! -s "$SALMON_INDEX/info.json" ]]; then
  salmon index --transcripts "$GENTROME" --decoys "$DECOYS" --keepDuplicates \
    --index "$SALMON_INDEX" --threads "$THREADS"
fi

missing_fastqc=()
while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  for fastq_path in "$fastq_1" "$fastq_2"; do
    [[ -s "$fastq_path" ]] || { echo "missing FASTQ: $fastq_path" >&2; exit 1; }
    fastq_name=$(basename "$fastq_path" .fastq.gz)
    [[ -s "$QC_DIR/${fastq_name}_fastqc.zip" ]] || missing_fastqc+=("$fastq_path")
  done
done < <(tail -n +2 "$SAMPLESHEET")
# Nothing downstream reads the FastQC archives, so SKIP_FASTQC=1 defers them.
if [[ ${#missing_fastqc[@]} -gt 0 && "${SKIP_FASTQC:-0}" != "1" ]]; then
  fastqc --threads "$THREADS" --outdir "$QC_DIR" "${missing_fastqc[@]}"
elif [[ ${#missing_fastqc[@]} -gt 0 ]]; then
  echo "SKIP_FASTQC=1: deferring FastQC for ${#missing_fastqc[@]} files"
fi

tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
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
  --design-sheet "$DESIGN_SHEET" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# Primary record: resistant (F10, F12) against susceptible (F8, F9) families before infection,
# 6 v 5 flask pools. Family is nested in resistance class, so it cannot be a covariate here;
# --replicates=0 accepts the unbalanced design (F8_T0_1 is not in SRA).
Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$PRIMARY_SHEET" "$TX2GENE" "$RESULTS_DIR/resistance_0h" \
  --reference=susceptible_0h --test=resistant_0h --replicates=0 \
  "--ma-title=Vibrio-resistant versus susceptible scallop larvae before infection"
# Flask pools within a family are near-identical (samples separate by family on PC1 and PC2),
# so the flask-level contrast overstates replication. This run sums each family's flasks and
# tests 2 resistant against 2 susceptible families, the independent units of the contrast.
Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$PRIMARY_SHEET" "$TX2GENE" "$RESULTS_DIR/resistance_0h_by_family" \
  --reference=susceptible_0h --test=resistant_0h --replicates=0 --min-samples=2 --collapse-by=family \
  "--ma-title=Resistant versus susceptible families before infection (flasks summed per family)"
# Infection response within each resistance class, blocking on family (12 libraries each).
for class in resistant susceptible; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet_infection_${class}.csv" \
    "$TX2GENE" "$RESULTS_DIR/infection_${class}" --reference="${class}_0h" --test="${class}_8h" --replicates=0 \
    --covariate=family "--ma-title=V. bivalvicida 8 h versus 0 h, ${class} families"
done
# Whether the 8 h response differs by class, with per-family responses as a consistency check.
Rscript "$SCRIPT_DIR/prjna891447_class_by_infection.R" "$ANALYSIS_ROOT" "$TX2GENE" "$RESULTS_DIR/class_by_infection"
