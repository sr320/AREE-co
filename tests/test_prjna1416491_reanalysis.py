import csv
import re
from collections import Counter

from aree.raw.fastq import run_mates
from scripts.prepare_prjna1416491_fastqs import DEFAULT_LOCATIONS, EXCLUDED_SAMPLES, TISSUES, load_manifest, write_contrast_sheet
from scripts.prepare_prjna1416491_evidence import CONTRASTS
from scripts.prepare_prjna1329250_fastqs import load_locations


MANIFEST = "data/manifests/APLA_COLDSTARV_RNASEQ_PRJNA1416491_runs.tsv"
TISSUE_CODE = {"digestive_gland": "D", "stomach": "S", "tube_feet": "T"}


def test_groups_match_library_names():
    rows = load_manifest(MANIFEST)
    assert set(Counter(row["condition"] for row in rows).values()) == {4}
    for row in rows:
        temperature, tissue, rep = re.fullmatch(r"([LN])([DST])([1-4])", row["library_name"]).groups()
        assert row["temperature"] == {"L": "low", "N": "normal"}[temperature]
        assert TISSUE_CODE[row["tissue"]] == tissue
        assert row["rep"] == row["replicate"] == rep
        assert row["condition"] == "{}_{}".format(row["tissue"], row["temperature"])
        assert run_mates(row) == ("1", "2")


def test_every_run_has_a_checksummed_ncbi_archive():
    assert set(load_locations(DEFAULT_LOCATIONS)) == {row["run_accession"] for row in load_manifest(MANIFEST)}


def test_cold_sheets_hold_one_tissue_and_drop_only_qc_outliers(tmp_path):
    rows = load_manifest(MANIFEST)
    expected = {"digestive_gland": {"normal": 3, "low": 4}, "stomach": {"normal": 3, "low": 3},
                "tube_feet": {"normal": 4, "low": 4}}
    for tissue in TISSUES:
        conditions = ("{}_normal".format(tissue), "{}_low".format(tissue))
        for excluded, counts in ((None, expected[tissue]), (set(), {"normal": 4, "low": 4})):
            path = tmp_path / "{}.csv".format(tissue)
            write_contrast_sheet(rows, conditions, path, excluded=excluded)
            sheet = list(csv.DictReader(path.open()))
            assert Counter(row["temperature"] for row in sheet) == counts
            assert {row["tissue"] for row in sheet} == {tissue}
    assert all(name.rsplit("_", 2)[0] in TISSUES for name in EXCLUDED_SAMPLES)


def test_one_record_per_tissue_sharing_the_animal_dependence_group():
    assert set(CONTRASTS) == set(TISSUES)
    assert len({spec["study_id"] for spec in CONTRASTS.values()}) == 3
    for tissue, spec in CONTRASTS.items():
        assert "dependence_group=PRJNA1416491_animals" in spec["quality_flags"]
        assert spec["results"].endswith("{0}_cold/{0}_low_vs_{0}_normal_deseq2_all_genes.tsv".format(tissue))
