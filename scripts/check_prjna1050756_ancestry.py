"""Pairwise allele-frequency distances and PCA: PRJNA1050756 libraries beside the PRJEB91724 hybrids.

Both sets are allele counts from scripts/check_replicate_genotypes.py pileup on the same 1,500 target transcripts.
usage: check_prjna1050756_ancestry.py DATA_ROOT   (holds PRJNA1050756/, PRJEB91724/ and reference/)
"""

import gzip
import sys
from pathlib import Path

import numpy as np


MIN_DEPTH = 10


def read_targets(targets_path, transcripts_path):
    """Return {transcript: reference base index, -1 where the base is not ACGT} for the target transcripts."""
    targets = set(Path(targets_path).read_text().split())
    sequences, current = {}, None
    with gzip.open(transcripts_path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                current = name if name in targets else None
                if current:
                    sequences[current] = []
            elif current:
                sequences[current].append(line.strip())
    return {name: np.array(["ACGT".find(base) for base in "".join(chunks).upper()])
            for name, chunks in sequences.items()}


def non_reference_frequencies(libraries, own, reference):
    """Non-reference allele frequency (NaN below MIN_DEPTH) at sites covered in most libraries of both studies."""
    frequencies, covered = [], []
    for transcript in libraries[0].files:
        counts = np.stack([library[transcript] for library in libraries]).astype(float)
        depth = counts.sum(2)
        bases = reference[transcript]
        reference_counts = counts[:, np.arange(counts.shape[1]), np.maximum(bases, 0)]
        deep = depth >= MIN_DEPTH
        keep = ((bases >= 0) & (deep[own].sum(0) >= 0.8 * own.sum())
                & (deep[~own].sum(0) >= 0.4 * (~own).sum()))
        frequencies.append((1 - reference_counts / np.maximum(depth, 1))[:, keep])
        covered.append(deep[:, keep])
    return np.where(np.concatenate(covered, 1), np.concatenate(frequencies, 1), np.nan)


def variable_sites(frequencies):
    mean = np.nanmean(frequencies, 0)
    return frequencies[:, (mean > 0.05) & (mean < 0.95)]


def principal_components(frequencies):
    """Return sample scores and variance fractions, with missing sites set to the site mean."""
    filled = np.where(np.isnan(frequencies), np.nanmean(frequencies, 0), frequencies)
    u, s, _ = np.linalg.svd(filled - filled.mean(0), full_matrices=False)
    return u * s, s ** 2 / (s ** 2).sum()


def main(data_root):
    root = Path(data_root)
    genotypes = root / "PRJNA1050756" / "genotype"
    own_paths = sorted(path for path in genotypes.glob("*.npz") if ".part" not in path.name)
    paths = own_paths + sorted((root / "PRJEB91724" / "genotype").glob("*.npz"))
    names = [path.name[:-len(".npz")] for path in paths]
    own = np.arange(len(paths)) < len(own_paths)
    reference = read_targets(genotypes / "targets.txt", root / "reference" / "GCF_963676685.1" / "rna.fna.gz")
    frequencies = non_reference_frequencies([np.load(path) for path in paths], own, reference)
    print("sites", frequencies.shape[1])
    # Uncovered sites count as neither fixed nor heterozygous.
    fixed = np.mean(np.nan_to_num(frequencies) > 0.9, 1)
    middle = np.nan_to_num(frequencies)
    heterozygous = np.mean((middle > 0.2) & (middle < 0.8), 1)

    variable = variable_sites(frequencies)
    print("variable", variable.shape[1])
    count = len(names)
    distance = np.full((count, count), np.nan)
    for i in range(count):
        for j in range(count):
            if i != j:
                distance[i, j] = np.nanmean(np.abs(variable[i] - variable[j]))
    scores, explained = principal_components(variable)
    print("var", explained[:4].round(3))
    for i, name in enumerate(names):
        nearest = int(np.nanargmin(distance[i]))
        print(f"{name:22s} sites {np.isfinite(frequencies[i]).sum():6d} fixed_nonref {fixed[i]:.4f} "
              f"het {heterozygous[i]:.4f} d_own {np.nanmean(distance[i, own]):.3f} "
              f"d_hyb {np.nanmean(distance[i, ~own]):.3f} min {distance[i, nearest]:.3f} "
              f"{names[nearest]:20s} PC {scores[i, 0]:.1f} {scores[i, 1]:.1f}")

    scores, explained = principal_components(variable_sites(frequencies[own]))
    print("own-only var", explained[:4].round(3))
    for name, row in zip(names, scores):
        print(name, row[:3].round(1))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
