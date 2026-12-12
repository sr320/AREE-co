import re
from collections import Counter

import yaml

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_ppec_reference import gene_id, translate
from scripts.prepare_prjna1197689_fastqs import DEFAULT_LOCATIONS, EXCLUDED_SAMPLES, load_manifest


MANIFEST = "data/manifests/PPEC_BURIAL_RNASEQ_PRJNA1197689_runs.tsv"


def test_conditions_match_library_names():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"control": 3, "burial": 3}
    for row in rows:
        letter, replicate = re.fullmatch(r"Patiria _([CE])([123])", row["library_name"]).groups()
        assert (row["condition"], row["replicate"]) == ({"C": "control", "E": "burial"}[letter], replicate)
        assert run_mates(row) == ("1", "2")
        for mate in ("1", "2"):
            assert row["fastq_{}".format(mate)].endswith("_{}.fastq.gz".format(mate))
            assert len(row["fastq_{}_md5".format(mate)]) == 32
    assert not EXCLUDED_SAMPLES


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(MANIFEST)}


def test_maker_gene_ids_are_prefixed():
    assert gene_id("maker-HiC_scaffold_6-snap-gene-0.23-mRNA-1") == "PPEC_maker-HiC_scaffold_6-snap-gene-0.23"
    assert gene_id("snap-HiC_scaffold_6-processed-gene-0.24-mRNA-12") == "PPEC_snap-HiC_scaffold_6-processed-gene-0.24"
    assert translate("ATGAAATAA") == "MK*"


def test_record_is_reanalyzed_but_not_harmonized():
    record = yaml.safe_load(open("registry/studies/PPEC_BURIAL_RNASEQ_PRJNA1197689.yaml"))
    assert record["analysis_status"] == "raw_reanalysis_complete_not_harmonized"
    assert "one RNA sample" in record["quality_control_status"]
