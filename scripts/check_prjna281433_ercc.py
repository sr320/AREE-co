#!/usr/bin/env python3
"""Check the PRJNA281433 treatment labels against the ERCC spike-ins in the reads.

Ertl et al. (2016) added ERCC mix 1 to the control RNA and mix 2 to the PAH RNA. The two mixes hold the
same 92 transcripts at ratios of 4, 1, 0.67 and 0.5, so each library's spike-in profile tells which mix, and
therefore which treatment, it received. Quantify each library against the ERCC sequences (NCBI Nucleotide
records titled "Synthetic construct external RNA control ERCC-...") with Salmon into
``<quant-dir>/<sample>/quant.sf``; this script writes each library's mean log2 abundance of the spikes
near 4:1 relative to those below 1:1, and fails if any label disagrees. The spikes are grouped leaving the
tested library out, so a library cannot vouch for itself.
"""

import argparse
import csv
import math
from pathlib import Path

MIN_READS = 200  # over all libraries


def read_counts(quant_dir, samples):
    counts = {}
    for sample in samples:
        with (Path(quant_dir) / sample / "quant.sf").open(newline="", encoding="utf-8") as handle:
            counts[sample] = {row["Name"]: float(row["NumReads"]) for row in csv.DictReader(handle, delimiter="\t")}
    return counts


def score_libraries(counts, conditions):
    """Return {sample: (score, other controls' mean, other PAH libraries' mean)}."""
    spikes = [name for name in next(iter(counts.values())) if sum(table[name] for table in counts.values()) >= MIN_READS]
    logs = {}
    for sample, table in counts.items():
        total = sum(table[name] for name in spikes)
        logs[sample] = {name: math.log2((table[name] + 0.5) / total) for name in spikes}

    def mean(values):
        values = list(values)
        return sum(values) / len(values)

    scores = {}
    for sample in counts:
        groups = {condition: [other for other in counts if other != sample and conditions[other] == condition]
                  for condition in ("control", "pah")}
        ratio = {name: mean(logs[other][name] for other in groups["control"])
                 - mean(logs[other][name] for other in groups["pah"]) for name in spikes}
        high = [name for name in spikes if ratio[name] > 1]
        low = [name for name in spikes if ratio[name] < -0.4]

        def score(library, high=high, low=low):
            return mean(logs[library][name] for name in high) - mean(logs[library][name] for name in low)

        scores[sample] = (score(sample), mean(map(score, groups["control"])), mean(map(score, groups["pah"])))
    return scores


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quant-dir", type=Path, required=True)
    parser.add_argument("--design-sheet", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("reports/analysis/PRJNA281433/ercc_label_check.tsv"))
    args = parser.parse_args()
    with args.design_sheet.open(newline="", encoding="utf-8") as handle:
        conditions = {row["sample"]: row["condition"] for row in csv.DictReader(handle)}
    counts = read_counts(args.quant_dir, conditions)
    scores = score_libraries(counts, conditions)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    wrong = []
    with args.output.open("w", encoding="utf-8") as handle:
        handle.write("sample\tlabel\tercc_reads\tscore\tother_controls_mean\tother_pah_mean\tcalled\n")
        for sample, (score, control, pah) in scores.items():
            called = "control" if abs(score - control) < abs(score - pah) else "pah"
            if called != conditions[sample]:
                wrong.append(sample)
            handle.write("{}\t{}\t{:.0f}\t{:.2f}\t{:.2f}\t{:.2f}\t{}\n".format(
                sample, conditions[sample], sum(counts[sample].values()), score, control, pah, called))
    if wrong:
        raise SystemExit("spike-in mix disagrees with the label for: {}".format(", ".join(wrong)))
    print("spike-in mix agrees with the label in all {} libraries".format(len(scores)))


if __name__ == "__main__":
    main()
