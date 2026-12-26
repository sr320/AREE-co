import csv

import yaml

from scripts.prepare_mgal_toxicant_evidence import ANALYSIS_METHOD, CONTRASTS
from scripts.prepare_mgal_toxicant_fastqs import STUDIES, load_manifest


EXPECTED = {
    # record: (sample size, rows, significant, mapped to M. gigas)
    "MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723": (12, 23670, 229, 9949),
    "MGAL_AMPA_D21_RNASEQ_PRJNA561723": (12, 23818, 43, 9976),
    "MGAL_GLYPHOSATE_AMPA_D21_RNASEQ_PRJNA561723": (12, 23564, 95, 9952),
    "MGAL_CBZ_RNASEQ_PRJNA611904": (10, 13077, 57, 7485),
    "MGAL_LOW_PH_RNASEQ_PRJNA611904": (10, 13453, 226, 7781),
    "MGAL_CBZ_LOW_PH_RNASEQ_PRJNA611904": (10, 15630, 155, 8466),
    "MGAL_MP_CE_RNASEQ_PRJNA1013380": (10, 20547, 39, 9436),
    "MGAL_MP_MBV_RNASEQ_PRJNA1013380": (10, 20680, 18, 9460),
    "MGAL_MP_MBI_RNASEQ_PRJNA1013380": (10, 21724, 78, 9643),
    "MGAL_MP_PCLV_RNASEQ_PRJNA1013380": (10, 21467, 207, 9600),
    "MGAL_MP_PCLI_RNASEQ_PRJNA1013380": (10, 20846, 941, 9476),
    "MGAL_MP_PEV_RNASEQ_PRJNA1013380": (10, 21150, 59, 9538),
    "MGAL_MP_PEI_RNASEQ_PRJNA1013380": (10, 21318, 112, 9565),
}
DEPENDENCE = {
    "PRJNA561723": "PRJNA561723_padova_glyphosate",
    "PRJNA611904": "PRJNA611904_ancona_carbamazepine_ph",
    "PRJNA1013380": "PRJNA1013380_siena_microparticles",
}


def _rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _record(study_id):
    with open("registry/studies/{}.yaml".format(study_id)) as handle:
        return yaml.safe_load(handle)


def test_manifests_load_with_the_designs_from_the_papers():
    sizes = {study: len(load_manifest(study)) for study in STUDIES}
    assert sizes == {"glyphosate": 48, "cbz_ph": 20, "microplastic": 40, "coc_caf": 32, "ibu_par": 40,
                     "four_pharma": 60, "cbz_val": 40, "mp_mixture": 32}
    # The 3' tag-seq studies are flagged so Salmon and DESeq2 drop the transcript-length correction.
    assert {study for study, spec in STUDIES.items() if spec.get("tag_seq")} == {
        "coc_caf", "ibu_par", "four_pharma", "cbz_val", "mp_mixture"}
    # Rep 5 of each PRJNA1018482 group is dated with day 44 although the paper gives 5 pools per day.
    unresolved = [row for row in load_manifest("four_pharma") if row["day"] == "unresolved"]
    assert sorted(row["replicate"] for row in unresolved) == ["5"] * 6
    # Gill and digestive gland of PRJNA1018444 come from the same mussels.
    mixture = load_manifest("mp_mixture")
    assert len({row["individual"] for row in mixture}) == 16
    # Each PRJNA1013380 library is a pool of 3 mussels from one tank.
    assert all(row["individual"].startswith("tank_pool_") for row in load_manifest("microplastic"))


def test_records_are_unpooled_and_share_a_dependence_group_per_bioproject():
    with open("config/synthesis_strata.yaml") as handle:
        strata = yaml.safe_load(handle)
    unpooled = {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert set(CONTRASTS) == set(EXPECTED)
    for study_id, (_results, _comparison, flags) in CONTRASTS.items():
        record = _record(study_id)
        bioproject = record["accessions"]["bioproject"]
        assert study_id.endswith(bioproject)
        assert "dependence_group={}".format(DEPENDENCE[bioproject]) in flags
        assert "shared_control_group" in flags
        assert record["analysis_status"] == "raw_reanalysis_harmonized"
        assert record["sample_size"] == EXPECTED[study_id][0]
        assert record["tissue"] == "digestive_gland"
        assert study_id in unpooled
        assert all(study_id not in stratum["study_ids"] for stratum in strata["strata"])
    assert _record("MGAL_LOW_PH_RNASEQ_PRJNA611904")["stressor_class"] == "ocean_acidification_pH"
    assert _record("MGAL_CBZ_LOW_PH_RNASEQ_PRJNA611904")["stressor_class"] == "multi_stressor_exposure"
    assert "cellulose" in _record("MGAL_MP_CE_RNASEQ_PRJNA1013380")["experimental_treatment"]
    assert "sex" in str(CONTRASTS["MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723"][2])


def test_weak_contrasts_say_so():
    # Fewer significant genes than the median of 20 balanced label shuffles: recorded as near-null.
    for study_id in ("MGAL_AMPA_D21_RNASEQ_PRJNA561723", "MGAL_MP_MBV_RNASEQ_PRJNA1013380"):
        assert "No evidence of a response beyond chance" in " ".join(_record(study_id)["limitations"])
    for study_id in ("MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723", "MGAL_LOW_PH_RNASEQ_PRJNA611904",
                     "MGAL_MP_PCLI_RNASEQ_PRJNA1013380"):
        assert "than any of 20 balanced label shuffles" in " ".join(_record(study_id)["limitations"])


def test_harmonized_counts():
    for study_id, (sample_size, count, significant_count, mapped_count) in EXPECTED.items():
        rows = _rows("data/harmonized/{}.tsv".format(study_id))
        assert len(rows) == count
        assert {row["sample_comparison"] for row in rows} == {CONTRASTS[study_id][1]}
        assert all(int(row["sample_size"]) == sample_size for row in rows)
        assert all(row["analysis_method"] == ANALYSIS_METHOD for row in rows)
        significant = [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
        assert len(significant) == significant_count
        assert len([row for row in rows if row["mapping_confidence"] != "unresolved"]) == mapped_count
