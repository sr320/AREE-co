import re
from collections import Counter
from pathlib import Path

import pandas as pd

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna1195080_fastqs import (
    CONTRASTS, DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, EXPECTED_CONDITIONS, PAIRED_CONTRASTS,
    load_manifest, paired_stars)


def test_conditions_and_inoculum_left_out():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    # SRR31632967 is the E2 inoculum (IN-E2-ECF), not an experimental star.
    assert "SRR31632967" not in {row["run_accession"] for row in rows}
    for row in rows:
        assert run_mates(row) == ("1", "2") and row["read_length_bp"] == "151"
        assert row["library_name"].startswith(row["replicate"] + "_2022_E2_")


def test_genotype_check_pairs_eleven_stars_across_time():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert len({row["individual"] for row in rows}) == 16
    assert {name: len(paired_stars(rows, c)) for name, c in PAIRED_CONTRASTS.items()} == {
        "exposed_within": 5, "control_within": 6}
    by_replicate = {row["replicate"]: row["individual"] for row in rows}
    assert by_replicate["PSCF092"] == by_replicate["PSCF034"] == "star_PSCF034"
    assert by_replicate["PSCF068"] == "star_PSCF064"
    # The primary contrast compares different stars.
    twist = [row["individual"] for row in rows if row["condition"] in CONTRASTS["twist"]]
    assert len(twist) == len(set(twist)) == 11


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_record_and_exclusions():
    import yaml

    from scripts.prepare_prjna1195080_evidence import QUALITY_FLAGS, STUDY_ID

    assert {"sampling_day_differs_between_groups", "metatranscriptome_rrna_depleted"} <= set(QUALITY_FLAGS)
    record = yaml.safe_load(Path("registry/studies/{}.yaml".format(STUDY_ID)).read_text())
    assert record["analysis_status"].startswith("raw_reanalysis") and record["sample_size"] == 11
    names = {"{}_{}".format(row["condition"], row["replicate"]) for row in load_manifest(DEFAULT_MANIFEST)}
    assert EXCLUDED_SAMPLES["twist"] == set()
    assert all(excluded <= names for excluded in EXCLUDED_SAMPLES.values())
    processed = pd.read_csv("data/processed/{}_rnaseq.tsv".format(STUDY_ID), sep="\t")
    significant = processed[processed.adjusted_p_value < 0.05]
    assert len(significant) == 6746 and (significant.effect_size > 0).sum() == 3440
