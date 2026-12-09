import re
from collections import Counter, defaultdict

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna934423_fastqs import DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXPECTED_CONDITIONS, load_manifest


# Stars biopsied both while asymptomatic and while wasting carry the within-star contrast.
BOTH_STATES = {"Po_08", "Po_09", "Po_15", "Po_19", "Po_20", "Po_37", "Po_38"}


def test_biopsy_labels_follow_table_s1():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    states = defaultdict(set)
    final = {}
    for row in rows:
        states[row["individual"]].add(row["condition"])
        final[row["individual"]] = row["final_state"]
        assert run_mates(row) == ("1", "2") and len(row["fastq_1_md5"]) == 32
    assert len(states) == 24
    assert Counter(final.values()) == {"asymptomatic": 8, "wasted": 16}
    assert {star for star, seen in states.items() if len(seen) == 2} == BOTH_STATES
    assert states["Po_10"] == {"asymptomatic"}
    assert all(seen == {"asymptomatic"} for star, seen in states.items() if final[star] == "asymptomatic")


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_record_uses_the_within_star_contrast():
    from pathlib import Path

    import yaml

    from scripts.prepare_prjna934423_evidence import QUALITY_FLAGS, STUDY_ID

    assert "within_individual_repeated_biopsies" in QUALITY_FLAGS
    record = yaml.safe_load(Path("registry/studies/{}.yaml".format(STUDY_ID)).read_text())
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert "--covariate=individual" in Path("scripts/run_prjna934423_salmon.sh").read_text()
