import re
from collections import Counter

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna1440140_fastqs import (
    DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXPECTED_COHORTS, EXPECTED_CONDITIONS, load_manifest)


def test_one_star_per_library_in_three_balanced_cohorts():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    assert Counter((row["cohort"], row["condition"]) for row in rows) == EXPECTED_COHORTS
    assert len({row["individual"] for row in rows}) == 28
    for row in rows:
        assert row["replicate"] == row["library_name"].replace("-", "")
        assert row["cohort"] == "{}_{}".format(row["sampling_date"][:4], row["age_class"])
        assert run_mates(row) == ("1", "2") and row["read_length_bp"] == "150"
        # Every exposed star had shown wasting signs by sampling; every control was healthy.
        assert (row["disease_sign"] == "healthy") == (row["condition"] == "control")


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_record_blocks_trial_and_age_class():
    from pathlib import Path

    from scripts.prepare_prjna1440140_evidence import QUALITY_FLAGS

    assert "experimental_inoculation" in QUALITY_FLAGS
    assert "--covariate=cohort" in Path("scripts/run_prjna1440140_salmon.sh").read_text()
    import yaml

    from scripts.prepare_prjna1440140_evidence import STUDY_ID
    from scripts.prepare_prjna1440140_fastqs import EXCLUDED_SAMPLES

    record = yaml.safe_load(Path("registry/studies/{}.yaml".format(STUDY_ID)).read_text())
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    # QC outliers come out of the primary fit only; each condition keeps at least 12 stars.
    rows = load_manifest(DEFAULT_MANIFEST)
    names = {"{}_{}".format(row["condition"], row["replicate"]) for row in rows}
    assert EXCLUDED_SAMPLES <= names
    kept = Counter(row["condition"] for row in rows
                   if "{}_{}".format(row["condition"], row["replicate"]) not in EXCLUDED_SAMPLES)
    assert kept == {"control": 13, "exposed": 12}
