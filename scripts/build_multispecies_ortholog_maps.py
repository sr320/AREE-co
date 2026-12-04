"""Build versioned multi-species ortholog mapping tables (anchored on Magallana gigas) from OrthoFinder outputs."""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import DEFAULT_RELEASE, build_all_multispecies_maps


# Results of `orthofinder -f proteomes -t 8 -a 4 -n 10sp` on proteomes staged by
# scripts/prepare_orthofinder_proteomes.py; pass --orthofinder-dir to point at your copy.
DEFAULT_ORTHOFINDER_DIR = Path("proteomes/OrthoFinder/Results_10sp")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orthofinder-dir", type=Path, default=DEFAULT_ORTHOFINDER_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path("data/mappings/orthologs"))
    parser.add_argument("--release", default=DEFAULT_RELEASE)
    args = parser.parse_args()

    summaries = build_all_multispecies_maps(
        results_dir=args.orthofinder_dir,
        output_dir=args.output_dir,
        release=args.release,
    )
    for item in summaries:
        print(
            "{species_code} ({species}): {total_mapped_genes} genes "
            "[1:1={one_to_one}, M:1={many_to_one}, 1:M={one_to_many}, M:N={many_to_many_inferred}]".format(**item)
        )


if __name__ == "__main__":
    main()
