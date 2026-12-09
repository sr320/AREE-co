import re
from collections import Counter, defaultdict

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna603587_fastqs import DEFAULT_LOCATIONS, EXPECTED_CONDITIONS, TISSUES, load_manifest


MANIFEST = "data/manifests/POCH_SSWD_RNASEQ_PRJNA603587_runs.tsv"
SYMPTOMATIC_ANIMALS = {"M0D055233U", "M0D055236X", "M0D055239A"}


def test_symptomatic_libraries_come_from_three_animals():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    assert {row["individual"] for row in rows if row["condition"] == "symptomatic"} == SYMPTOMATIC_ANIMALS
    assert len({row["individual"] for row in rows}) == 18
    states = defaultdict(set)
    for row in rows:
        states[row["individual"]].add(row["condition"])
    assert [animal for animal, seen in states.items() if len(seen) == 2] == ["M0D055239A"]


def test_each_tissue_has_two_or_three_symptomatic_animals():
    rows = load_manifest(MANIFEST)
    per_tissue = Counter((row["tissue"], row["condition"]) for row in rows)
    assert per_tissue == {("dermis", "asymptomatic"): 14, ("dermis", "symptomatic"): 2,
                          ("pyloric_caecum", "asymptomatic"): 15, ("pyloric_caecum", "symptomatic"): 2,
                          ("tube_feet", "asymptomatic"): 14, ("tube_feet", "symptomatic"): 3}
    codes = dict(zip(TISSUES, ("DE", "PC", "TF")))
    for row in rows:
        assert row["replicate"] == "{}_{}".format(row["individual"][-4:], codes[row["tissue"]])
        assert run_mates(row) == ("1", "2") and len(row["fastq_1_md5"]) == 32


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_tissue_records_share_one_dependence_group():
    from pathlib import Path

    import yaml

    from scripts.prepare_prjna603587_evidence import CONTRASTS

    assert set(CONTRASTS) == set(TISSUES)
    sizes = Counter((row["tissue"]) for row in load_manifest(MANIFEST))
    for tissue, spec in CONTRASTS.items():
        assert "dependence_group=PRJNA603587_animals" in spec["quality_flags"]
        assert "tissue={}".format(tissue) in spec["quality_flags"]
        record = yaml.safe_load(Path("registry/studies/{}.yaml".format(spec["study_id"])).read_text())
        assert record["tissue"] == tissue and record["sample_size"] == sizes[tissue]
        assert record["analysis_status"] == "raw_reanalysis_harmonized"
        assert "PRJNA603587_animals" in record["limitations"][0]
    assert not Path("registry/studies/POCH_SSWD_RNASEQ_PRJNA603587.yaml").exists()
