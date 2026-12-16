import csv
from pathlib import Path
from statistics import median

import pytest
import yaml


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


ROWS = read_tsv("reports/analysis/label_shuffles/summary.tsv")
FLAGS = {"POCH_SSWD_RNASEQ_PRJNA934423": "not_distinguishable_from_shuffled_labels",
         "POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587": "borderline_against_shuffled_labels",
         "CGIG_TIREPARTICLE_RNASEQ_PRJNA856813": "not_distinguishable_from_shuffled_labels",
         "CGIG_TIRELEACHATE_RNASEQ_PRJNA856813": "borderline_against_shuffled_labels"}
# The leachate reads were mapped again for the check: 48 genes, against 46 in the record.
PUBLISHED = {"CGIG_TIRELEACHATE_RNASEQ_PRJNA856813": 46}


@pytest.mark.parametrize("row", ROWS, ids=lambda row: "{}-{}".format(row["study_id"], row["null"]))
def test_summary_matches_its_counts_and_the_harmonized_record(row):
    counts = [int(value) for value in row["counts"].split(",")]
    real = int(row["significant"])
    assert len(counts) == int(row["shuffles"])
    assert (median(counts), max(counts)) == (float(row["median"]), int(row["max"]))
    assert sum(count >= real for count in counts) == int(row["at_least_real"])
    evidence = read_tsv("data/harmonized/{}.tsv".format(row["study_id"]))
    assert sum(float(gene["adjusted_p_value"] or 1) < 0.05 for gene in evidence) == PUBLISHED.get(row["study_id"], real)
    flagged = {flag for gene in evidence for flag in gene["quality_flags"].split(";") if flag.endswith("_shuffled_labels")}
    assert flagged == {FLAGS[row["study_id"]]} if row["study_id"] in FLAGS else not flagged


def test_every_checked_record_reports_the_result_and_only_weak_ones_are_flagged():
    studies = {row["study_id"] for row in ROWS}
    assert len(studies) == 15
    assert {row["study_id"] for row in ROWS if int(row["at_least_real"])} == set(FLAGS)
    readme = Path("reports/analysis/label_shuffles/README.md").read_text()
    for study_id in studies:
        record = yaml.safe_load(Path("registry/studies/{}.yaml".format(study_id)).read_text())
        assert "Label check (scripts/check_label_shuffles.R" in record["quality_control_status"]
        assert study_id in readme
