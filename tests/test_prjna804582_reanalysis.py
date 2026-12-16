import csv
from collections import Counter
from pathlib import Path

import pytest
import yaml

from aree.raw.fastq import run_mates
from scripts.prepare_prjna804582_evidence import STUDIES, UNIQUE_TARGET_MAP


REPORTS = Path("reports/analysis/PRJNA804582")
MANIFEST = Path("data/manifests/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582_runs.tsv")


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def significant(rows):
    return [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]


def test_design_is_three_pools_per_tissue_condition_and_injection():
    rows = read_tsv(MANIFEST)
    assert set(Counter((row["tissue"], row["condition"], row["injection"]) for row in rows).values()) == {3}
    assert len(rows) == 24
    assert sum(int(row["read_count"]) for row in rows) == 288891317
    assert all(run_mates(row) == ("1", "2") for row in rows)


def test_genotypes_pair_the_tissues():
    rows = read_tsv(REPORTS / "genotype_pairs.tsv")
    same = [float(row["allele_frequency_difference"]) for row in rows if row["same_name_pair"] == "True"]
    other = [float(row["allele_frequency_difference"]) for row in rows if row["same_name_pair"] == "False"]
    assert (len(same), len(other)) == (12, 264)
    assert max(same) < min(other)


def test_hemocyte_gene_count_depends_on_the_controls_but_directions_do_not():
    rows = [row for row in read_tsv(REPORTS / "fit_checks.tsv") if row["tissue"] == "hemocyte"]
    triples = {row["detail"]: row for row in rows if row["check"] == "without_three_controls"}
    counts = [int(row["significant"]) for row in triples.values()]
    assert (len(counts), min(counts), max(counts)) == (20, 184, 6476)
    assert min(int(row["primary_genes_same_direction"]) for row in triples.values()) == 3046
    failed = [row["sample"] for row in read_tsv(REPORTS / "library_checks.tsv") if row["fails_outlier_rule"] == "TRUE"]
    assert failed == ["control_ASHe1", "control_ATHe1", "control_ATHe2"]
    assert int(triples[",".join(failed)]["significant"]) == 209
    assert "gene_count_depends_on_three_control_libraries" in STUDIES["hemocyte"]["quality_flags"]
    assert "gene_count_depends_on_three_control_libraries" not in STUDIES["heart"]["quality_flags"]


def test_one_week_response_is_repeated_in_hemocytes_only():
    rows = {row["tissue"]: row for row in read_tsv(REPORTS / "prjna289038_comparison.tsv")}
    assert [(row["significant_both"], row["same_direction"]) for row in (rows["heart"], rows["hemocyte"])] == [("42", "17"), ("551", "511")]


@pytest.mark.parametrize("tissue, expected", [("heart", (23765, 263, 8378, 114)), ("hemocyte", (21695, 3050, 7989, 1475))])
def test_records_are_harmonized_flagged_and_unpooled(tissue, expected):
    study_id = STUDIES[tissue]["study_id"]
    record = yaml.safe_load(open("registry/studies/{}.yaml".format(study_id)))
    assert (record["analysis_status"], record["sample_size"]) == ("raw_reanalysis_harmonized", 12)
    strata = yaml.safe_load(open("config/synthesis_strata.yaml"))
    assert study_id in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(study_id not in stratum["study_ids"] for stratum in strata["strata"])
    rows = read_tsv("data/harmonized/{}.tsv".format(study_id))
    targets = {row["feature_id_original"]: row["feature_id_standardized"] for row in read_tsv(UNIQUE_TARGET_MAP)}
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert (len(rows), len(significant(rows)), len(mapped), len(significant(mapped))) == expected
    assert all(set(STUDIES[tissue]["quality_flags"]) <= set(row["quality_flags"].split(";")) for row in rows)
    assert all(row["feature_id_standardized"] == targets[row["feature_id_original"]] for row in mapped)
    # 18S and 28S rRNA genes are left out of the counts
    assert not {row["feature_id_original"] for row in rows} & {"NCBI:GeneID:134262977", "NCBI:GeneID:134249642"}
