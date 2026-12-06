import re
from collections import Counter

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna868810_fastqs import DEFAULT_LOCATIONS, EXCLUDED_SAMPLES, load_manifest


MANIFEST = "data/manifests/APLA_STARVATION_RNASEQ_PRJNA868810_runs.tsv"


def test_conditions_match_library_names():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"fed": 2, "starved": 6}
    for row in rows:
        arm, replicate = re.fullmatch(r"([FS])([1-6])", row["library_name"]).groups()
        assert row["condition"] == {"F": "fed", "S": "starved"}[arm] and row["replicate"] == replicate
        assert run_mates(row) == ("1", "2")
    assert all(name.rsplit("_", 1)[0] in ("fed", "starved") for name in EXCLUDED_SAMPLES)


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(MANIFEST)}
