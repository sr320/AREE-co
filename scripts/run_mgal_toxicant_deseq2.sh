#!/usr/bin/env bash
# Fit the labelled Mytilus galloprovincialis toxicant contrasts from run_mgal_toxicant_salmon.sh output.
# usage: run_mgal_toxicant_deseq2.sh RAW_ROOT [REFERENCE_DIR] [STUDY_DIR ...]
#
# Each exposed group is compared with the controls sampled with it, in a design sheet holding only those two groups:
#   PRJNA561723  gly, ampa and mix against ctrl, separately at day 7 and day 21 (6 v 6), ~ sex + condition,
#                because sex is unbalanced (5 of 6 day-21 controls are male) and digestive gland carries gonad.
#   PRJNA611904  carbamazepine v control and low_ph v control at pH 8.2 and 7.6, the combination v control, and
#                carbamazepine_low_ph v low_ph (carbamazepine under low pH); 5 v 5 pools of 5 mussels.
#   PRJNA1013380 each of the 7 microparticle groups against ctrl (5 v 5).
# The QuantSeq 3' tag-seq projects are fitted with --tag-seq=yes (no transcript-length offset), each treatment
# against the controls of the same day or tissue:
#   PRJNA1018470 cocaine, caffeine and mix at day 28 (exposure) and day 42 (after 14 days' recovery); 4 v 4.
#                Held: two day-28 cocaine libraries are the same RNA as two controls.
#   PRJNA1018856 ibuprofen, paroxetine and mix at day 30 (exposure) and day 44 (recovery); 5 v 5 pools of 3.
#   PRJNA1018482 gemfibrozil, metformin, ramipril, venlafaxine and mix at day 30 (4 v 4) and day 44 (5 v 5);
#                the six rep-5 pools whose day the metadata cannot resolve are left out.
#   PRJNA851736  carbamazepine, valsartan and mix at day 14 and day 28; 5 v 5 pools of 3.
#   PRJNA1018444 each microplastic mixture (vpm, epm, rtr) in digestive gland and in gill; 4 v 4 mussels (held:
#                expressed SNPs show mislabelled libraries, reports/analysis/PRJNA1018444/README.md).
# Further arguments name study directories (e.g. MGAL_CBZ_VALSARTAN_RNASEQ_PRJNA851736) to fit only those.
# Every fit also writes Salmon QC for its libraries. Mitochondrial reads (mostly mt rRNA) are not in the RefSeq
# transcriptome or its decoys and stay unmapped, so mapping rates are low; summarize_salmon_qc.py reports mapped reads.
set -euo pipefail
RAW_ROOT="${1:?usage: run_mgal_toxicant_deseq2.sh RAW_ROOT [REFERENCE_DIR]}"
REFERENCE_DIR="${2:-data/reference/GCF_965363235.1}"
ONLY=("${@:3}")
want() { # STUDY_DIR: true if it exists and is selected (all are, when none are named)
  [[ -d "$RAW_ROOT/$1/salmon" ]] || return 1
  [[ ${#ONLY[@]} -eq 0 ]] && return 0
  local s; for s in "${ONLY[@]}"; do [[ "$s" == "$1" ]] && return 0; done; return 1
}
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

fit() { # ROOT NAME REFERENCE TEST TITLE [extra options]
  local root="$1" name="$2" reference="$3" test="$4" title="$5"; shift 5
  local results="$root/deseq2"
  mkdir -p "$results"
  awk -F, -v r="$reference" -v t="$test" 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print; next} $c["condition"]==r || $c["condition"]==t' \
    <(tr -d '\r' < "$root/deseq2_samplesheet_all.csv") > "$results/design_$name.csv"
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$root/salmon" "$results/design_$name.csv" "$REFERENCE_DIR/tx2gene.tsv" \
    "$results/$name" --reference="$reference" --test="$test" --replicates=0 --min-samples=3 "--ma-title=$title" "$@"
}
qc() { # ROOT
  python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$1/salmon" --design-sheet "$1/deseq2_samplesheet_all.csv" \
    --output "$1/salmon_qc_summary.tsv"
}

ROOT="$RAW_ROOT/MGAL_GLYPHOSATE_RNASEQ_PRJNA561723"
if want MGAL_GLYPHOSATE_RNASEQ_PRJNA561723; then
  qc "$ROOT"
  for day in 7 21; do
    for group in gly ampa mix; do
      fit "$ROOT" "${group}_d$day" "ctrl_d$day" "${group}_d$day" "M. galloprovincialis digestive gland: $group v control, day $day" --covariate=sex
    done
  done
fi

ROOT="$RAW_ROOT/MGAL_CBZ_PH_RNASEQ_PRJNA611904"
if want MGAL_CBZ_PH_RNASEQ_PRJNA611904; then
  qc "$ROOT"
  fit "$ROOT" carbamazepine control carbamazepine "M. galloprovincialis digestive gland: carbamazepine v control, pH 8.2"
  fit "$ROOT" low_ph control low_ph "M. galloprovincialis digestive gland: pH 7.6 v 8.2"
  fit "$ROOT" carbamazepine_low_ph control carbamazepine_low_ph "M. galloprovincialis digestive gland: carbamazepine at pH 7.6 v control"
  fit "$ROOT" carbamazepine_at_low_ph low_ph carbamazepine_low_ph "M. galloprovincialis digestive gland: carbamazepine v none, both at pH 7.6"
fi

ROOT="$RAW_ROOT/MGAL_MICROPLASTIC_RNASEQ_PRJNA1013380"
if want MGAL_MICROPLASTIC_RNASEQ_PRJNA1013380; then
  qc "$ROOT"
  for group in ce mbv mbi pclv pcli pev pei; do
    fit "$ROOT" "$group" ctrl "$group" "M. galloprovincialis digestive gland: $group microparticles v control"
  done
fi

tagseq_days() { # STUDY_DIR TISSUE_OR_LABEL "DAYS" "GROUPS"
  local study="$1" label="$2" days="$3" groups="$4" day group
  want "$study" || return 0
  ROOT="$RAW_ROOT/$study"
  qc "$ROOT"
  for day in $days; do
    for group in $groups; do
      fit "$ROOT" "${group}_$day" "ctl_$day" "${group}_$day" "M. galloprovincialis $label: $group v control, $day" --tag-seq=yes
    done
  done
}
tagseq_days MGAL_COCAINE_CAFFEINE_RNASEQ_PRJNA1018470 "digestive gland" "d28 d42" "cocaine caffeine mix"
tagseq_days MGAL_IBU_PAROXETINE_RNASEQ_PRJNA1018856 "digestive gland" "d30 d44" "ibuprofen paroxetine mix"
tagseq_days MGAL_FOUR_PHARMA_RNASEQ_PRJNA1018482 "digestive gland" "d30 d44" "gemfibrozil metformin ramipril venlafaxine mix"
tagseq_days MGAL_CBZ_VALSARTAN_RNASEQ_PRJNA851736 "digestive gland" "d14 d28" "carbamazepine valsartan mix"
tagseq_days MGAL_MP_MIXTURE_RNASEQ_PRJNA1018444 "mussel" "dg gi" "vpm epm rtr"
