import csv
import re
from collections import Counter

import yaml

from aree.raw.fastq import run_mates
from aree.raw.sra import load_locations
from scripts.prepare_olur_gse98355_reference import ASSIGNMENTS, EXPECTED_CONTIGS, MAX_EVALUE
from scripts.prepare_prjna384801_evidence import QUALITY_FLAGS, STUDY_ID, UNIQUE_TARGET_MAP
from scripts.prepare_prjna384801_fastqs import DEFAULT_LOCATIONS, DEFAULT_MANIFEST, EXCLUDED_SAMPLES, load_manifest


POPULATIONS = {"MA": "Marshall", "OP": "Oyster Point", "LL": "Loch Lomond"}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_design_is_six_oysters_per_population_and_salinity():
    rows = load_manifest(DEFAULT_MANIFEST)
    assert Counter((row["population"], row["condition"]) for row in rows) == {
        (population, condition): 6 for population in POPULATIONS.values() for condition in ("control", "low_salinity")}
    assert len({row["individual"] for row in rows}) == 36
    for row in rows:
        code, salinity = re.fullmatch(r"(MA|OP|LL)(33|5)_[1-6]", row["replicate"]).groups()
        assert row["population"] == POPULATIONS[code]
        assert row["condition"] == {"33": "control", "5": "low_salinity"}[salinity]
        number = int(re.fullmatch(r"TE(\d\d)[A-C]", row["library_name"]).group(1))
        assert row["lane"] == "L00{}".format(3 + (number - 1) // 12)
        assert run_mates(row) == ("1", "2")


def test_population_labels_follow_titles_where_geo_disagrees():
    # GEO's population characteristic says Marshall for these two; expressed SNPs place them in Oyster Point.
    rows = {row["library_name"]: row for row in load_manifest(DEFAULT_MANIFEST)}
    assert rows["TE29C"]["population"] == rows["TE36C"]["population"] == "Oyster Point"


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(DEFAULT_MANIFEST)}


def test_contig_assignments_are_one_gene_per_contig():
    rows = read_tsv(ASSIGNMENTS)
    contigs = [row["transcript_id"] for row in rows]
    assert len(contigs) == len(set(contigs)) == 36611 < EXPECTED_CONTIGS
    assert all(re.fullmatch(r"oystercontig_\d+", contig) for contig in contigs)
    assert all(re.fullmatch(r"NCBI:GeneID:\d+", row["gene_id"]) for row in rows)
    assert all(float(row["evalue"]) <= MAX_EVALUE for row in rows)
    assert len({row["gene_id"] for row in rows}) == 15753


def test_record_is_harmonized_and_unpooled():
    assert EXCLUDED_SAMPLES == {"low_salinity_LL5_3"}
    assert "qc_outlier_excluded=low_salinity_LL5_3" in QUALITY_FLAGS
    record = yaml.safe_load(open("registry/studies/{}.yaml".format(STUDY_ID)))
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert record["sample_size"] == 36 - len(EXCLUDED_SAMPLES)
    strata = yaml.safe_load(open("config/synthesis_strata.yaml"))
    assert STUDY_ID in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(STUDY_ID not in stratum["study_ids"] for stratum in strata["strata"])


def test_harmonized_evidence_keeps_edulis_ids_and_maps_to_gigas():
    rows = read_tsv("data/harmonized/{}.tsv".format(STUDY_ID))
    assert len(rows) == 15601
    assert all(row["species"] == "Ostrea lurida" for row in rows)
    targets = {row["feature_id_original"]: row["feature_id_standardized"] for row in read_tsv(UNIQUE_TARGET_MAP)}
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert len(mapped) == 11430
    assert all(row["feature_id_standardized"] == targets[row["feature_id_original"]] for row in mapped)
    significant = [row for row in mapped if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
    assert len(significant) == 3995


def test_depth_sensitivity_strips_crlf_before_filtering_on_lane():
    # The design sheets end lines with CRLF and lane is the last column, so a bare comparison never matches.
    script = open("scripts/run_prjna384801_salmon.sh").read()
    line = next(line for line in script.splitlines() if '$7 != "L004"' in line)
    assert line.startswith("tr -d '\\r' <")


def test_population_tables_match_the_record():
    contrasts = {(row["fit"], row["contrast"]): int(row["significant_padj_lt_0.05"])
                 for row in read_tsv("reports/analysis/PRJNA384801/population_contrasts.tsv")}
    assert contrasts["primary", "omnibus_population_by_salinity"] == 272
    assert contrasts["primary", "response_LL_minus_OP"] == 13
    assert contrasts["deep_libraries", "omnibus_population_by_salinity"] == 150
    genes = Counter(row["population"] for row in read_tsv("reports/analysis/PRJNA384801/population_response_genes.tsv"))
    assert genes == {code: contrasts["primary", "response_{}_minus_others".format(code)] for code in ("LL", "MA", "OP")}
    sets = read_tsv("reports/analysis/PRJNA384801/population_gene_sets.tsv")
    assert {row["n"] for row in sets if row["libraries"] == "deep_libraries"} == {"22"}
