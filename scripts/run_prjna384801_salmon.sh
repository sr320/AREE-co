#!/usr/bin/env bash
# Quantify the 36 PRJNA384801 Ostrea lurida whole-oyster libraries (3 populations x 33 or 5 ppt x 6
# oysters; Maynard et al. 2018) against the authors' de novo transcriptome (GEO GSE98355), then fit low
# salinity against control.
# The reference is built by scripts/prepare_olur_gse98355_reference.py: contigs are grouped into genes by
# their best DIAMOND hit in the O. edulis RefSeq proteome, so gene IDs are O. edulis GeneIDs. The
# contigs come with no genome annotation to take decoys from, so the Salmon index has no decoys.
#
# Fits (all ~ lane + ... + condition; the three HiSeq lanes are unbalanced across groups):
#   low_salinity/                     primary: 18 v 17, ~ lane + population + condition
#   low_salinity_all_libraries/       the same with every library (18 v 18)
#   low_salinity_deep_libraries/      the same without the shallow libraries (22)
#   low_salinity_<population>/        within each population, ~ lane + condition
#   population*/                      ~ lane + population * condition on the same three sets
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GSE98355"}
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

# The primary fit leaves out any QC outliers named in prepare_prjna384801_fastqs.py.
for variant in "" "_all"; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/low_salinity${variant:+_all_libraries}" --reference=control --test=low_salinity \
    --replicates=0 --covariate=lane+population "--ma-title=5 ppt versus 33 ppt, whole O. lurida (lane- and population-blocked)"
done

# Within-population fits from the primary design sheet (population is the sixth column).
for population in "Marshall" "Oyster Point" "Loch Lomond"; do
  slug=$(echo "$population" | tr 'A-Z ' 'a-z_')
  sheet="$ANALYSIS_ROOT/deseq2_samplesheet_${slug}.csv"
  awk -F, -v pop="$population" 'NR == 1 || $6 == pop' "$ANALYSIS_ROOT/deseq2_samplesheet.csv" > "$sheet"
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$sheet" "$TX2GENE" \
    "$RESULTS_DIR/low_salinity_${slug}" --reference=control --test=low_salinity --replicates=0 --covariate=lane \
    "--ma-title=5 ppt versus 33 ppt, whole O. lurida, $population (lane-blocked)"
done

# Sensitivity: only libraries sequenced past 5 M read pairs (drops lane L004 and two shallow L003 libraries).
# The design sheets have CRLF line endings, so strip them before comparing the last column (lane).
tr -d '\r' < "$ANALYSIS_ROOT/deseq2_samplesheet.csv" | awk -F, 'NR == 1 || ($7 != "L004" && $1 !~ /^low_salinity_OP5_[13]$/)' \
  > "$ANALYSIS_ROOT/deseq2_samplesheet_deep.csv"
Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet_deep.csv" "$TX2GENE" \
  "$RESULTS_DIR/low_salinity_deep_libraries" --reference=control --test=low_salinity --replicates=0 \
  --covariate=lane+population "--ma-title=5 ppt versus 33 ppt, whole O. lurida, deep libraries only"

# Do the populations respond differently? ~ lane + population * condition, with the same two sensitivity sets.
for variant in "" "_all" "_deep"; do
  suffix=$variant
  if [[ -n "$variant" ]]; then suffix="${variant}_libraries"; fi
  Rscript "$SCRIPT_DIR/run_prjna384801_population_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/population${suffix}"
done
