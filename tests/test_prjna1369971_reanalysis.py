import csv
import re
from collections import Counter

import yaml

from scripts.prepare_prjna1369971_evidence import QUALITY_FLAGS, RESULTS, STUDY_ID


MANIFEST = "data/manifests/{}_runs.tsv".format(STUDY_ID)
LOCATIONS = "data/manifests/{}_sra_locations.tsv".format(STUDY_ID)


def _rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_manifest_columns_match_library_names():
    rows = _rows(MANIFEST)
    assert len(rows) == 61
    for row in rows:
        source, temperature, time, replicate = re.fullmatch(
            r"(AUS|INN)_(15|20|25)_(T[12])_([A-H]\d_\d+[AB]?)", row["library_name"]).groups()
        assert (row["source"], row["temperature_c"], row["time"], row["replicate"]) == (source, temperature, time, replicate)
        assert row["condition"] == source + temperature + time
    primary = [row for row in rows if row["temperature_c"] in {"15", "25"}]
    assert Counter((row["source"], row["temperature_c"], row["time"]) for row in primary) == {
        (source, temperature, time): 5 for source in ("AUS", "INN") for temperature in ("15", "25") for time in ("T1", "T2")}
    assert len({row["individual"] for row in rows}) == 61
    assert {row["run_accession"] for row in _rows(LOCATIONS)} == {row["run_accession"] for row in rows}


def test_record_is_harmonized_and_unpooled():
    with open("registry/studies/{}.yaml".format(STUDY_ID)) as handle:
        record = yaml.safe_load(handle)
    assert record["analysis_status"] == "raw_reanalysis_harmonized"
    assert record["data_availability"]["processed"] is True
    assert record["sample_size"] == 40
    with open("config/synthesis_strata.yaml") as handle:
        strata = yaml.safe_load(handle)
    assert STUDY_ID in {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert all(STUDY_ID not in stratum["study_ids"] for stratum in strata["strata"])
    assert {"one_header_tank_per_temperature", "holding_tank_unknown"} <= set(QUALITY_FLAGS)
    assert str(RESULTS).endswith("deseq2/primary/T25_vs_T15_deseq2_all_genes.tsv")


def test_harmonized_evidence_counts_and_heat_direction():
    rows = _rows("data/harmonized/{}.tsv".format(STUDY_ID))
    assert len(rows) == 29182
    assert all(row["species"] == "Mytilus edulis" for row in rows)
    assert all(row["analysis_method"].startswith("Salmon_2.3.4_") for row in rows)
    significant = [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
    assert len(significant) == 6421
    mapped = [row for row in rows if row["mapping_confidence"] != "unresolved"]
    assert len(mapped) == 9729
    assert all(row["mapping_release"].endswith("_v9") for row in mapped)
    # Positive effects are higher at 25 C: BiP (GeneID 139513054) is induced.
    bip = [row for row in rows if row["feature_id_original"] == "NCBI:GeneID:139513054"]
    assert len(bip) == 1 and float(bip[0]["effect_size"]) > 1
