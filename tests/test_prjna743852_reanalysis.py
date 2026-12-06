import csv
import re
from collections import Counter

from aree.raw.fastq import run_mates
from scripts.prepare_ccho_tsa_reference import ASSIGNMENTS, ASSIGNMENT_FIELDS, EXPECTED_CONTIGS, MAX_EVALUE
from scripts.prepare_prjna743852_fastqs import EXCLUDED_SAMPLES, load_manifest, record_rows


MANIFEST = "data/manifests/CCHO_AZAMETHIPHOS_RNASEQ_PRJNA743852_runs.tsv"
DRUGS = {"Ctrl": "control", "AC": "azamethiphos", "DC": "deltamethrin"}
STAGES = {"T1": "trochophore", "T2": "d_larva"}


def test_conditions_match_library_names():
    rows = load_manifest(MANIFEST)
    for row in rows:
        drug, dose, stage, replicate = re.fullmatch(r"(Ctrl|AC|DC)([12]?)-?(T[12])-([123])", row["library_name"]).groups()
        assert row["drug"] == DRUGS[drug] and row["stage"] == STAGES[stage]
        assert row["dose_ppb"] == {"": "0", "1": "10", "2": "1000"}[dose]
        expected = "control" if drug == "Ctrl" else "{}_{}ppb".format(DRUGS[drug], row["dose_ppb"])
        assert row["condition"] == expected and row["replicate"] == "{}_{}".format(row["stage"], replicate)
        assert run_mates(row) == ("1",) and len(row["fastq_1_md5"]) == 32
    record = record_rows(rows)
    assert Counter((row["condition"], row["stage"]) for row in record) == {
        (condition, stage): 3 for condition in ("control", "azamethiphos_1000ppb") for stage in STAGES.values()}
    assert all(name.rsplit("_", 2)[0] in ("control", "azamethiphos_1000ppb") for name in EXCLUDED_SAMPLES)


def test_contig_assignments_are_one_gene_per_contig():
    with open(ASSIGNMENTS, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == ASSIGNMENT_FIELDS
        rows = list(reader)
    contigs = [row["transcript_id"] for row in rows]
    assert len(contigs) == len(set(contigs)) and 0 < len(contigs) < EXPECTED_CONTIGS
    assert all(re.fullmatch(r"GJJD01\d{6}\.1", contig) for contig in contigs)
    assert all(re.fullmatch(r"NCBI:GeneID:\d+", row["gene_id"]) for row in rows)
    assert all(float(row["evalue"]) <= MAX_EVALUE for row in rows)
