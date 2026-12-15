import csv
import re
from collections import Counter

import yaml

from aree.raw.fastq import run_mates
from scripts.prepare_prjna1227433_evidence import QUALITY_FLAGS, RESULTS, STUDY_ID
from scripts.prepare_prjna1227433_fastqs import DEFAULT_LOCATIONS, EXCLUDED_SAMPLES, load_manifest
from scripts.prepare_prjna1329250_fastqs import load_locations


MANIFEST = "data/manifests/MGAL_VIBRIO_BATH_RNASEQ_PRJNA1227433_runs.tsv"


def test_conditions_match_library_names_and_biosamples():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"control": 3, "vibrio": 3}
    assert len({row["individual"] for row in rows}) == 6
    for row in rows:
        match = re.fullmatch(r"mussel([CI])(\d)", row["library_name"])
        assert match, row["library_name"]
        arm, number = match.groups()
        assert row["condition"] == {"C": "control", "I": "vibrio"}[arm]
        assert row["replicate"] == arm + number
        assert "HM{}_{}".format(arm, number) in row["assignment_evidence"]
        assert run_mates(row) == ("1", "2")


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(MANIFEST)}


def test_primary_fit_leaves_out_the_qc_outlier_only():
    assert EXCLUDED_SAMPLES == {"vibrio_I2"}
    assert "qc_outlier_excluded=vibrio_I2" in QUALITY_FLAGS
    assert "dependence_group=PRJNA1227433_mussels" in QUALITY_FLAGS
    assert str(RESULTS).endswith("deseq2/vibrio_bath/vibrio_vs_control_deseq2_all_genes.tsv")


def test_record_is_harmonized_and_unpooled():
    record = yaml.safe_load(open("registry/studies/{}.yaml".format(STUDY_ID)))
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert record["data_availability"]["processed"] is True
    assert record["sample_size"] == 5
    strata = yaml.safe_load(open("config/synthesis_strata.yaml"))
    assert STUDY_ID in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(STUDY_ID not in stratum["study_ids"] for stratum in strata["strata"])


def test_harmonized_evidence_keeps_galloprovincialis_ids_and_maps_to_gigas():
    with open("data/harmonized/{}.tsv".format(STUDY_ID)) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 14336
    assert all(row["species"] == "Mytilus galloprovincialis" for row in rows)
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert len(mapped) == 7842
    assert all(row["mapping_release"].endswith("_v7") for row in mapped)
    significant = [row for row in mapped if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
    assert len(significant) == 428
