"""Do the PRJNA804582 heart and hemocyte libraries of one name come from the same oysters?

Compares allele frequencies at expressed SNPs between every pair of the 24 libraries. Input is one sorted BAM
per run (<run>.bam, HISAT2 on the S. glomerata genome GCA_003671525.1; 1 M read pairs is enough), a BED of
well-expressed genes and the genome FASTA; needs samtools. Sites need 10 reads in at least 16 libraries and a
pooled alternative-allele frequency of 0.15-0.85. ``expected_if_same`` simulates two draws from one RNA pool
at the observed depths. Writes one row per pair of libraries.
"""

import argparse
import collections
import csv
import itertools
import re
import subprocess
from pathlib import Path

import numpy as np

MANIFEST = Path("data/manifests/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582_runs.tsv")


def allele_counts(bases):
    bases = re.sub(r"\^.", "", bases)
    while True:
        indel = re.search(r"[+-](\d+)", bases)
        if not indel:
            return collections.Counter(bases.upper())
        bases = bases[:indel.start()] + bases[indel.end() + int(indel.group(1)):]


def pileup(samtools, bams, bed, genome):
    process = subprocess.Popen([samtools, "mpileup", "-q", "20", "-Q", "25", "-d", "400", "-l", str(bed), "-f", str(genome)]
                               + [str(bam) for bam in bams], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True)
    alternative, depth = [], []
    for line in process.stdout:
        fields = line.rstrip("\n").split("\t")
        if (np.array(fields[3::3], int) >= 10).sum() < 16:
            continue
        counts = [allele_counts(bases) for bases in fields[4::3]]
        pooled = sum(counts, collections.Counter())
        allele = max("ACGT", key=lambda base: pooled[base])
        alt = np.array([count[allele] for count in counts])
        total = alt + np.array([count["."] + count[","] for count in counts])
        if total.sum() and 0.15 < alt.sum() / total.sum() < 0.85:
            alternative.append(alt)
            depth.append(total)
    if process.wait():
        raise RuntimeError("samtools mpileup failed")
    return np.array(alternative), np.array(depth)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bam-dir", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--output", type=Path, default=Path("reports/analysis/PRJNA804582/genotype_pairs.tsv"))
    args = parser.parse_args()
    with MANIFEST.open(newline="") as handle:
        runs = sorted(csv.DictReader(handle, delimiter="\t"), key=lambda row: row["library_name"])
    alt, depth = pileup(args.samtools, [args.bam_dir / (row["run_accession"] + ".bam") for row in runs], args.bed, args.genome)
    rng = np.random.default_rng(1)
    rows = []
    for i, j in itertools.combinations(range(len(runs)), 2):
        use = (depth[:, i] >= 10) & (depth[:, j] >= 10)
        a, b, n, m = alt[use, i], alt[use, j], depth[use, i], depth[use, j]
        shared = (a + b) / (n + m)
        rows.append({"library_1": runs[i]["library_name"], "library_2": runs[j]["library_name"], "sites": int(use.sum()),
                     "same_name_pair": runs[i]["oyster_pair"] == runs[j]["oyster_pair"],
                     "allele_frequency_difference": round(float(np.abs(a / n - b / m).mean()), 4),
                     "expected_if_same": round(float(np.abs(rng.binomial(n, shared) / n - rng.binomial(m, shared) / m).mean()), 4)})
    rows.sort(key=lambda row: row["allele_frequency_difference"])
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    same = [row["allele_frequency_difference"] for row in rows if row["same_name_pair"]]
    other = [row["allele_frequency_difference"] for row in rows if not row["same_name_pair"]]
    print("{} sites; same-name pairs {:.3f}-{:.3f}, all other pairs {:.3f}-{:.3f}".format(
        len(alt), min(same), max(same), min(other), max(other)))


if __name__ == "__main__":
    main()
