import re
from collections import Counter

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna1437503_fastqs import DEFAULT_LOCATIONS, EXCLUDED_SAMPLES, load_manifest


MANIFEST = "data/manifests/AAMU_BURIAL_RNASEQ_PRJNA1437503_runs.tsv"


def test_conditions_match_library_names():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"control": 3, "burial": 3}
    for row in rows:
        condition, replicate = re.fullmatch(r"Asterias_amurensis_(burial|control)-([123])", row["library_name"]).groups()
        assert (row["condition"], row["replicate"]) == (condition, replicate)
        assert run_mates(row) == ("1", "2")
        for mate in ("1", "2"):
            assert row["fastq_{}".format(mate)].endswith("_{}.fastq.gz".format(mate))
            assert len(row["fastq_{}_md5".format(mate)]) == 32
    assert all(name.rsplit("_", 1)[0] in ("control", "burial") for name in EXCLUDED_SAMPLES)


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(MANIFEST)}

