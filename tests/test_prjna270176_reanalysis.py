import re
from collections import Counter
from pathlib import Path

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna270176_fastqs import (
    DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, EXPECTED_CONDITIONS, load_manifest)


def test_one_star_per_library_and_duplicate_upload_left_out():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    assert len({row["individual"] for row in rows}) == 6
    # SRR1708168 repeats the exposed Friday Harbor reads already in SRR1708165.
    assert "SRR1708168" not in {row["run_accession"] for row in rows}
    for row in rows:
        assert run_mates(row) == ("1", "2") and row["read_length_bp"] == "101"
        prefix = "Phel_Treated_" if row["condition"] == "exposed" else "Phel_Control_"
        assert row["library_name"] == prefix + row["replicate"]
    sites = Counter((row["site"], row["condition"]) for row in rows)
    assert sites[("Langley", "exposed")] == 1 and sites[("Dabob_Bay", "control")] == 1


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_record_flags_the_filtrate_and_site_confounding():
    import yaml

    from scripts.prepare_prjna270176_evidence import QUALITY_FLAGS, STUDY_ID

    assert {"filtrate_0.22um_agent_unresolved", "site_partly_confounded"} <= set(QUALITY_FLAGS)
    assert "--covariate" not in Path("scripts/run_prjna270176_salmon.sh").read_text()
    record = yaml.safe_load(Path("registry/studies/{}.yaml".format(STUDY_ID)).read_text())
    assert record["analysis_status"].startswith("raw_reanalysis")
    names = {"{}_{}".format(row["condition"], row["replicate"]) for row in load_manifest(DEFAULT_MANIFEST)}
    assert EXCLUDED_SAMPLES <= names
