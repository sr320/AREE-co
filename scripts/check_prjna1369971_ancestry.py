"""Expressed-SNP ancestry and identity check for the PRJNA1369971 pilot (Norwegian Mytilus gill).

Allele counts come from scripts/check_replicate_genotypes.py pileup (Salmon --writeMappings SAM, 1M read
pairs per library) on the 1,500 target transcripts chosen by its ``targets`` command. M. trossulus and
M. galloprovincialis alleles differ from the M. edulis reference, so hybrid mussels should show more
fixed non-reference sites, more heterozygous sites, and separate on the first principal component.

usage: check_prjna1369971_ancestry.py GENO_DIR TRANSCRIPTS_FASTA_GZ
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_prjna1050756_ancestry import principal_components, read_targets, variable_sites  # noqa: E402

MIN_DEPTH = 10


def frequencies(libraries, reference):
    """Non-reference allele frequency (NaN below MIN_DEPTH) at sites covered in at least 80% of libraries."""
    columns, covered = [], []
    for transcript in libraries[0].files:
        counts = np.stack([library[transcript] for library in libraries]).astype(float)
        depth = counts.sum(2)
        bases = reference[transcript]
        reference_counts = counts[:, np.arange(counts.shape[1]), np.maximum(bases, 0)]
        deep = depth >= MIN_DEPTH
        keep = (bases >= 0) & (deep.sum(0) >= 0.8 * len(libraries))
        columns.append((1 - reference_counts / np.maximum(depth, 1))[:, keep])
        covered.append(deep[:, keep])
    return np.where(np.concatenate(covered, 1), np.concatenate(columns, 1), np.nan)


def main(geno_dir, transcripts):
    paths = sorted(Path(geno_dir).glob("*.npz"))
    names = [path.stem for path in paths]
    reference = read_targets(Path(geno_dir) / "targets.txt", transcripts)
    values = frequencies([np.load(path) for path in paths], reference)
    filled = np.nan_to_num(values)
    fixed = np.mean(filled > 0.9, 1)
    heterozygous = np.mean((filled > 0.2) & (filled < 0.8), 1)
    variable = variable_sites(values)
    count = len(names)
    distance = np.full((count, count), np.nan)
    for i in range(count):
        for j in range(count):
            if i != j:
                distance[i, j] = np.nanmean(np.abs(variable[i] - variable[j]))
    scores, explained = principal_components(variable)
    print(f"sites {values.shape[1]}  variable {variable.shape[1]}  PC variance {explained[:4].round(3)}")
    print("library\tsites\tfixed_nonref\thet\tmean_distance\tnearest_distance\tnearest\tPC1\tPC2")
    for i, name in enumerate(names):
        nearest = int(np.nanargmin(distance[i]))
        print(f"{name}\t{np.isfinite(values[i]).sum()}\t{fixed[i]:.4f}\t{heterozygous[i]:.4f}\t"
              f"{np.nanmean(distance[i]):.3f}\t{distance[i, nearest]:.3f}\t{names[nearest]}\t"
              f"{scores[i, 0]:.1f}\t{scores[i, 1]:.1f}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
