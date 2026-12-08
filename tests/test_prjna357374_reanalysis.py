import csv
import re
from collections import Counter

import pytest

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_prjna357374_evidence import GENE_ID_PATTERN, augustus_annotations, prepare
from scripts.prepare_prjna357374_fastqs import DEFAULT_LOCATIONS, EXCLUDED_INDIVIDUALS, load_manifest


MANIFEST = "data/manifests/POCH_HEAT_RNASEQ_PRJNA357374_runs.tsv"


def test_each_individual_is_sampled_once_per_temperature():
    rows = load_manifest(MANIFEST)
    assert Counter(row["condition"] for row in rows) == {"control": 10, "heat": 10}
    for row in rows:
        individual, timepoint = re.fullmatch(r"(Po\d+)_(t[03])", row["library_name"]).groups()
        assert row["individual"] == row["replicate"] == individual
        assert (timepoint, row["temperature_c"], row["condition"]) in {("t0", "12", "control"), ("t3", "15", "heat")}
        assert run_mates(row) == ("1", "2")
        assert row["fastq_1_md5"] and row["fastq_2_md5"]
    assert "Po4" not in {row["individual"] for row in rows}


def test_primary_fit_drops_whole_outlier_individuals():
    # control_Po8 fails the VST outlier rule; its heat library would be unpaired, so Po8 goes.
    individuals = {row["individual"] for row in load_manifest(MANIFEST)}
    assert EXCLUDED_INDIVIDUALS == {"Po8"} and EXCLUDED_INDIVIDUALS <= individuals
    assert len(individuals - EXCLUDED_INDIVIDUALS) == 9

def test_every_run_has_a_checksummed_ncbi_archive():
    locations = load_locations(DEFAULT_LOCATIONS)
    assert set(locations) == {row["run_accession"] for row in load_manifest(MANIFEST)}
    assert all(re.fullmatch(r"[0-9a-f]{32}", row["sra_md5"]) and int(row["sra_size"]) > 0 for row in locations.values())


def test_augustus_ids_export_without_refseq_annotations(tmp_path):
    tx2gene = tmp_path / "tx2gene.tsv"
    tx2gene.write_text("transcript_id\tgene_id\nPOCH_M3ND50_g1.t1\tPOCH_M3ND50_g1\n"
                       "POCH_M3ND50_g1.t2\tPOCH_M3ND50_g1\nPOCH_M3ND50_g7.t1\tPOCH_M3ND50_g7\n")
    assert set(augustus_annotations(tx2gene)) == {"POCH_M3ND50_g1", "POCH_M3ND50_g7"}
    results = tmp_path / "results.tsv"
    results.write_text("feature_id_standardized\tlog2FoldChange\tlfcSE\tpvalue\tpadj\n"
                       "POCH_M3ND50_g1\t1.5\t0.3\t1e-6\t1e-4\nPOCH_M3ND50_g7\t-0.2\t0.4\t0.6\tNA\n")
    processed, mapping, annotations = (tmp_path / name for name in ("p.tsv", "m.tsv", "a.tsv"))
    assert prepare(results, tx2gene, processed, mapping, annotations) == 2
    rows = list(csv.DictReader(processed.open(), delimiter="\t"))
    assert [row["feature_id_original"] for row in rows] == ["POCH_M3ND50_g1", "POCH_M3ND50_g7"]
    assert "fdr_lt_0.05" in rows[0]["quality_flags"] and "paired_by_individual" in rows[0]["quality_flags"]
    assert {row["mapping_evidence"] for row in csv.DictReader(mapping.open(), delimiter="\t")} == {
        "direct_gene_id_from_augustus_tx2gene"}


def test_refseq_ids_are_rejected_for_the_augustus_reference(tmp_path):
    tx2gene = tmp_path / "tx2gene.tsv"
    tx2gene.write_text("transcript_id\tgene_id\nPOCH_M3ND50_g1.t1\tPOCH_M3ND50_g1\n")
    results = tmp_path / "results.tsv"
    results.write_text("feature_id_standardized\tlog2FoldChange\tlfcSE\tpvalue\tpadj\nNCBI:GeneID:1\t1\t0.1\t0.1\t0.2\n")
    assert not re.fullmatch(GENE_ID_PATTERN, "NCBI:GeneID:1")
    with pytest.raises(ValueError, match="Unexpected current-reference identifier"):
        prepare(results, tx2gene, tmp_path / "p.tsv", tmp_path / "m.tsv", tmp_path / "a.tsv")
