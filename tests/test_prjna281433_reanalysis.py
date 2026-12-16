import csv
from collections import Counter
from pathlib import Path
from statistics import median

import yaml

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna281433_evidence import QUALITY_FLAGS, STUDY_ID, UNIQUE_TARGET_MAP
from scripts.prepare_prjna281433_fastqs import DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, load_manifest


REPORTS = Path("reports/analysis/PRJNA281433")


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def significant(rows):
    return [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]


def test_design_is_six_distinct_oysters_per_group():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"control": 6, "pah": 6}
    assert len({row["individual"] for row in rows}) == 12
    assert sum(int(row["read_count"]) for row in rows) == 206585658
    assert all(run_mates(row) == ("1", "2") for row in rows)
    assert EXCLUDED_SAMPLES == {"pah_PAH499"}
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in rows}


def test_only_one_lane_holds_both_treatments():
    lanes = {}
    for row in load_manifest(DEFAULT_MANIFEST):
        lanes.setdefault(row["lane"], set()).add(row["condition"])
    assert {lane for lane, conditions in lanes.items() if len(conditions) == 2} == {"L007"}
    assert "lane_partly_confounded_with_treatment" in QUALITY_FLAGS


def test_spike_ins_confirm_every_label():
    rows = read_tsv(REPORTS / "ercc_label_check.tsv")
    assert len(rows) == 12
    assert all(row["label"] == row["called"] for row in rows)


def test_shuffled_labels_find_as_many_genes_as_the_treatment():
    table = read_tsv(REPORTS / "label_check.tsv")
    primary, = [int(row["significant"]) for row in table if row["check"] == "primary"]
    shuffled = [int(row["significant"]) for row in table if row["check"] == "shuffled"]
    assert (primary, len(shuffled), median(shuffled)) == (28, 60, 43.5)
    assert sum(count >= primary for count in shuffled) == 51
    assert "not_distinguishable_from_shuffled_labels" in QUALITY_FLAGS
    genes = read_tsv(REPORTS / "significant_genes.tsv")
    assert len(genes) == 28
    assert sum(int(row["oysters_with_10_reads"]) <= 5 for row in genes) == 19


def test_record_is_harmonized_and_unpooled():
    record = yaml.safe_load(open("registry/studies/{}.yaml".format(STUDY_ID)))
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert record["sample_size"] == 11
    strata = yaml.safe_load(open("config/synthesis_strata.yaml"))
    assert STUDY_ID in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(STUDY_ID not in stratum["study_ids"] for stratum in strata["strata"])


def test_harmonized_evidence_keeps_cuccullata_ids_and_maps_to_gigas():
    rows = read_tsv("data/harmonized/{}.tsv".format(STUDY_ID))
    targets = {row["feature_id_original"]: row["feature_id_standardized"] for row in read_tsv(UNIQUE_TARGET_MAP)}
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert (len(rows), len(significant(rows)), len(mapped), len(significant(mapped))) == (29258, 28, 10134, 3)
    assert {row["species"] for row in rows} == {"Saccostrea glomerata"}
    assert all("not_distinguishable_from_shuffled_labels" in row["quality_flags"] for row in rows)
    assert all(row["feature_id_standardized"] == targets[row["feature_id_original"]] for row in mapped)
    # 18S and 28S rRNA genes are left out of the counts
    assert not {row["feature_id_original"] for row in rows} & {"NCBI:GeneID:134262977", "NCBI:GeneID:134249642"}
