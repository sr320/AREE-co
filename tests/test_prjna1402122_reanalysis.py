import re
from collections import Counter

import yaml

from aree.raw.fastq import run_mates
from scripts.prepare_prjna1402122_evidence import PRIMARY, results_path
from scripts.prepare_prjna1402122_fastqs import (
    CONTRASTS, DEFAULT_LOCATIONS, DOSES, EXCLUDED_SAMPLES, contrast_rows, load_manifest)
from scripts.prepare_prjna1329250_fastqs import load_locations


MANIFEST = "data/manifests/AFRA_NEEM_RNASEQ_PRJNA1402122_runs.tsv"
GROUP_CODE = {"juvenile": "L", "male": "AM", "female": "AF"}
JUVENILE_DOSE = {"1": "neem100ppm", "2": "neem200ppm", "3": "neem300ppm", "4": "neem400ppm"}
ADULT_DOSE = {"1": "neem250ppm", "2": "neem500ppm"}


def test_conditions_match_library_names_and_biosamples():
    rows = load_manifest(MANIFEST)
    assert len(rows) == 33
    assert set(Counter(row["condition"] for row in rows).values()) == {3}
    for row in rows:
        group, level = row["condition"].split("_", 1)
        match = re.fullmatch(r"AF({})(C|T)(\d)?(?:_(\d))?(_bup)?".format(GROUP_CODE[group]), row["library_name"])
        assert match, row["library_name"]
        _, arm, number, rep, _ = match.groups()
        if arm == "C":
            assert level == "control" and number == row["replicate"]
        else:
            assert level == (JUVENILE_DOSE if group == "juvenile" else ADULT_DOSE)[number]
            assert rep == row["replicate"]
        dose = "0" if level == "control" else level[len("neem"):-len("ppm")]
        assert "dose_ppm={}".format(dose) in row["assignment_evidence"]
        assert run_mates(row) == ("1", "2")


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(MANIFEST)}


def test_each_contrast_holds_one_group_control_and_one_dose():
    rows = load_manifest(MANIFEST)
    assert not EXCLUDED_SAMPLES
    assert len(CONTRASTS) == 8
    for group, dose in CONTRASTS:
        sheet = contrast_rows(rows, group, dose)
        assert Counter(row["condition"] for row in sheet) == {
            "{}_control".format(group): 3, "{}_{}".format(group, dose): 3}


def test_primary_contrast_is_the_highest_dose_below_lethality():
    assert {group: spec["dose"] for group, spec in PRIMARY.items()} == {
        "juvenile": "neem200ppm", "male": "neem250ppm", "female": "neem250ppm"}
    for group, spec in PRIMARY.items():
        assert spec["dose"] in DOSES[group]
        assert "dependence_group=PRJNA1402122_artemia_lab" in spec["quality_flags"]
        assert str(results_path(group)).endswith(
            "{0}_{1}/{0}_{1}_vs_{0}_control_deseq2_all_genes.tsv".format(group, spec["dose"]))
        record = yaml.safe_load(open("registry/studies/{}.yaml".format(spec["study_id"])))
        assert record["sample_size"] == 6
        assert record["analysis_status"] == "raw_reanalysis_harmonized"
        assert "HARMONIZATION_TBD" not in record["quality_control_status"]
