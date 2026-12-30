#!/usr/bin/env bash
# Fit the contrasts of reports/analysis/heat_shock_30C/PLAN.md from finished Salmon output.
# Each contrast is fitted alone (~ condition). heat33_C4 is left out: under 5 million mapped fragments.
#   PRJEB48959/deseq2/{heat30,heat33,lowsal}/   5 v 5, 4 v 5, 5 v 5
#   PRJNA954971/deseq2/heat30/                  3 v 3
#   PRJEB41447/deseq2/heat32/                   4 v 5
#   */deseq2/summed/                            the two primary contrasts with each tested family summed into one feature
# usage: run_heat_shock_30c_deseq2.sh ROOT   (ROOT holds the three project folders and reference/)
set -euo pipefail
ROOT="${1:?usage: run_heat_shock_30c_deseq2.sh ROOT}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
GENES="$SCRIPT_DIR/../reports/analysis/heat_shock_30C/family_genes.tsv"
MEDU="$ROOT/reference/GCF_963676685.1/tx2gene.tsv"
MGAL="$ROOT/reference/GCF_965363235.1/tx2gene.tsv"

fit() { # PROJECT NAME TEST MIN_SAMPLES TX2GENE TITLE
  local results="$ROOT/$1/deseq2"; mkdir -p "$results"
  tr -d '\r' < "$ROOT/$1/deseq2_samplesheet.csv" |
    awk -F, -v test="$3" 'NR==1 || (($2=="control" || $2==test) && $1!="heat33_C4")' > "$results/design_$2.csv"
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$ROOT/$1/salmon" "$results/design_$2.csv" "$5" "$results/$2" \
    --reference=control --test="$3" --replicates=0 --min-samples="$4" "--ma-title=$6" > "$results/$2.log" 2>&1
  echo "== $1 $2"; cat "$results/$2/analysis_summary.tsv"
}
summed_map() { # TX2GENE OUTPUT : family genes take their family's name, every other gene is unchanged
  python - "$GENES" "$1" "$2" <<'PY'
import sys
import pandas as pd
genes, source, output = sys.argv[1:]
family = pd.read_csv(genes, sep="\t").set_index("gene_id").family
family = family[family.isin(["HSP70 inducible", "BAG3", "small HSP", "HSP90"])]
table = pd.read_csv(source, sep="\t", dtype=str)
table["gene_id"] = table.gene_id.map(family).fillna(table.gene_id)
table.to_csv(output, sep="\t", index=False)
PY
}

for project in PRJEB48959 PRJNA954971 PRJEB41447; do
  mkdir -p "$ROOT/$project/deseq2"
  python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$ROOT/$project/salmon" \
    --design-sheet "$ROOT/$project/deseq2_samplesheet.csv" --output "$ROOT/$project/deseq2/salmon_qc.tsv"
done
fit PRJEB48959 heat30 heat30 5 "$MEDU" "Greenland M. edulis gill: 30 v 5 C air"
fit PRJNA954971 heat30 heat30 3 "$MGAL" "Zhoushan M. galloprovincialis gill: 30 v 18 C"
fit PRJEB41447 heat32 heat32 4 "$MEDU" "Greenland subtidal M. edulis gill: 32 C air v unheated"
fit PRJEB48959 heat33 heat33 4 "$MEDU" "Greenland M. edulis gill: 33 v 5 C air"
fit PRJEB48959 lowsal lowsal 5 "$MEDU" "Greenland M. edulis gill: 15 v 23 permille"
summed_map "$MEDU" "$ROOT/PRJEB48959/deseq2/tx2gene_summed.tsv"
summed_map "$MGAL" "$ROOT/PRJNA954971/deseq2/tx2gene_summed.tsv"
fit PRJEB48959 summed heat30 5 "$ROOT/PRJEB48959/deseq2/tx2gene_summed.tsv" "PRJEB48959, families summed"
fit PRJNA954971 summed heat30 3 "$ROOT/PRJNA954971/deseq2/tx2gene_summed.tsv" "PRJNA954971, families summed"
