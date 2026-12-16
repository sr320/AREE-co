import csv
from collections import Counter

import pytest
import yaml

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna289038_evidence import COMMON_FLAGS, CONTRASTS, UNIQUE_TARGET_MAP
from scripts.prepare_prjna289038_fastqs import DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, load_manifest


# study ID -> exported genes, significant, translated, translated and significant
EXPECTED = {
    "SGLO_LOWSALINITY_RNASEQ_PRJNA289038": (29117, 1086, 10026, 576),
    "SGLO_HEAT_RNASEQ_PRJNA289038": (28856, 715, 10000, 315),
    "SGLO_MULTISTRESS_RNASEQ_PRJNA289038": (29751, 3212, 10093, 1534),
}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def significant(rows):
    return [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]


def test_design_is_six_distinct_oysters_per_group():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == dict.fromkeys(
        ("control", "low_salinity", "heat", "heat_low_salinity"), 6)
    assert len({row["individual"] for row in rows}) == 24
    assert sum(int(row["read_count"]) for row in rows) == 401137009
    assert all(run_mates(row) == ("1", "2") for row in rows)
    assert EXCLUDED_SAMPLES == set()


def test_every_lane_holds_controls_and_treated_oysters():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert {row["flowcell"] for row in rows} == {"C4HNRACXX"}
    lanes = {lane: {row["condition"] for row in rows if row["lane"] == lane} for lane in ("L005", "L006", "L007", "L008")}
    assert all("control" in conditions and len(conditions) >= 3 for conditions in lanes.values())
    assert {lane for lane, conditions in lanes.items() if "heat_low_salinity" not in conditions} == {"L006", "L007"}


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}


@pytest.mark.parametrize("study_id", EXPECTED)
def test_records_are_harmonized_unpooled_and_share_a_dependence_group(study_id):
    record = yaml.safe_load(open("registry/studies/{}.yaml".format(study_id)))
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert record["sample_size"] == 12
    strata = yaml.safe_load(open("config/synthesis_strata.yaml"))
    assert study_id in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(study_id not in stratum["study_ids"] for stratum in strata["strata"])
    assert study_id in CONTRASTS and "dependence_group=PRJNA289038_controls" in COMMON_FLAGS


@pytest.mark.parametrize("study_id", EXPECTED)
def test_harmonized_evidence_keeps_cuccullata_ids_and_maps_to_gigas(study_id):
    rows = read_tsv("data/harmonized/{}.tsv".format(study_id))
    targets = {row["feature_id_original"]: row["feature_id_standardized"] for row in read_tsv(UNIQUE_TARGET_MAP)}
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert (len(rows), len(significant(rows)), len(mapped), len(significant(mapped))) == EXPECTED[study_id]
    assert all(row["species"] == "Saccostrea glomerata" for row in rows)
    assert all("dependence_group=PRJNA289038_controls" in row["quality_flags"] for row in rows)
    assert all(row["feature_id_standardized"] == targets[row["feature_id_original"]] for row in mapped)


def test_rrna_genes_are_left_out():
    # LOC134262977 (SSU) and LOC134249642 (LSU) take up to 11% and 7% of reads in some libraries.
    for study_id in EXPECTED:
        genes = {row["feature_id_original"] for row in read_tsv("data/processed/{}_rnaseq.tsv".format(study_id))}
        assert not genes & {"NCBI:GeneID:134262977", "NCBI:GeneID:134249642"}


def test_comparison_tables_do_not_claim_a_reversed_response():
    table = {row["treatment"]: row for row in read_tsv("reports/analysis/PRJNA289038/olurida_comparison.tsv")}
    low = table["low_salinity"]
    assert (low["significant_both"], low["same_direction"], low["relabelings"]) == ("221", "38", "924")
    assert all(float(row["exact_p_two_sided"]) > 0.05 for row in table.values())
    assert len(read_tsv("reports/analysis/PRJNA289038/olurida_opposed_genes.tsv")) == 221 - 38
    for pair in read_tsv("reports/analysis/PRJNA289038/treatment_pairs.tsv"):
        assert float(pair["lfc_correlation_split_controls"]) < float(pair["lfc_correlation_shared_controls"])
