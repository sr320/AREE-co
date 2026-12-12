import re
from collections import Counter
from pathlib import Path

import pandas as pd

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna559846_fastqs import (
    DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, EXPECTED_CONDITIONS, load_manifest)

# Núñez-Acuña et al. (2020) Table 1: strain -> drug, and SRA "R" (low efficacy) or "S" (high).
STRAINS = {
    "strainA": ("azamethiphos", "Aza-R", "low"), "strainB": ("azamethiphos", "Aza-S", "high"),
    "strainC": ("deltamethrin", "Delta-R", "low"), "strainD": ("deltamethrin", "Delta-S", "high"),
    "strainE": ("cypermethrin", "Ciper-R", "low"), "strainF": ("cypermethrin", "Ciper-S", "high"),
}
DOSE_PPB = {"azamethiphos": "8", "deltamethrin": "3", "cypermethrin": "5"}


def test_one_exposed_and_one_control_pool_per_strain():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == EXPECTED_CONDITIONS
    assert Counter(row["strain"] for row in rows) == {strain: 2 for strain in STRAINS}
    for row in rows:
        drug, prefix, sensitivity = STRAINS[row["strain"]]
        assert (row["drug"], row["sensitivity"]) == (drug, sensitivity)
        suffix = "exp" if row["condition"] == "exposed" else "Ctrl"
        assert row["library_name"] == "{}-{}_1".format(prefix, suffix)
        assert row["dose_ppb"] == (DOSE_PPB[drug] if row["condition"] == "exposed" else "0")
        assert run_mates(row) == ("1", "2") and row["read_length_bp"] == "151"
        # The NovaSeq runs only: not the duplicate uploads, small-RNA or HiSeq technical runs.
        assert 10011221 <= int(row["run_accession"][3:]) <= 10011232


def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_outlier_rule_drops_a_whole_strain():
    assert EXCLUDED_SAMPLES == {"control_strainD", "exposed_strainD"}
    names = {"{}_{}".format(row["condition"], row["replicate"]) for row in load_manifest(DEFAULT_MANIFEST)}
    assert EXCLUDED_SAMPLES <= names


def test_record_and_processed_evidence():
    import yaml

    from scripts.prepare_prjna559846_evidence import QUALITY_FLAGS, STUDY_ID

    assert {"pooled_individuals", "drug_differs_between_strains", "fragmentary_gene_models"} <= set(QUALITY_FLAGS)
    record = yaml.safe_load(Path("registry/studies/{}.yaml".format(STUDY_ID)).read_text())
    assert record["analysis_status"] == "raw_reanalysis_harmonized" and record["sample_size"] == 5
    assert record["genome_assembly"] == "GCA_013387185.1"
    processed = pd.read_csv("data/processed/{}_rnaseq.tsv".format(STUDY_ID), sep="\t")
    assert processed.feature_id_original.str.fullmatch(r"FKW44_\d{6}").all()
    significant = processed[processed.adjusted_p_value < 0.05]
    assert len(significant) == 20 and (significant.effect_size > 0).sum() == 14
