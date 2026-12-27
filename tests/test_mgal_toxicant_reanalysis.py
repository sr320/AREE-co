import csv
from pathlib import Path

import numpy as np
import yaml

from scripts.check_replicate_genotypes import compare_pairwise
from scripts.prepare_mgal_toxicant_evidence import ANALYSIS_METHOD, CONTRASTS, TAG_SEQ_METHOD, analysis_method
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
    # 3' tag-seq, end of exposure
    "MGAL_IBUPROFEN_D30_RNASEQ_PRJNA1018856": (10, 12371, 26, 7108),
    "MGAL_PAROXETINE_D30_RNASEQ_PRJNA1018856": (10, 12440, 27, 7238),
    "MGAL_IBUPROFEN_PAROXETINE_D30_RNASEQ_PRJNA1018856": (10, 11437, 755, 6755),
    "MGAL_GEMFIBROZIL_D30_RNASEQ_PRJNA1018482": (8, 10138, 34, 6165),
    "MGAL_METFORMIN_D30_RNASEQ_PRJNA1018482": (8, 11321, 86, 6649),
    "MGAL_RAMIPRIL_D30_RNASEQ_PRJNA1018482": (8, 9904, 88, 6200),
    "MGAL_VENLAFAXINE_D30_RNASEQ_PRJNA1018482": (8, 9846, 41, 5912),
    "MGAL_FOUR_PHARMA_MIX_D30_RNASEQ_PRJNA1018482": (8, 11432, 79, 6885),
    "MGAL_CBZ_D14_RNASEQ_PRJNA851736": (10, 14243, 74, 7748),
    "MGAL_VALSARTAN_D14_RNASEQ_PRJNA851736": (10, 14152, 34, 7539),
    "MGAL_CBZ_VALSARTAN_D14_RNASEQ_PRJNA851736": (10, 14343, 52, 7650),
}
# Fitted but held: expressed SNPs show libraries that are not the mussels their labels say.
HELD = ("PRJNA1018444", "PRJNA1018470")
DEPENDENCE = {
    "PRJNA561723": "PRJNA561723_padova_glyphosate",
    "PRJNA611904": "PRJNA611904_ancona_carbamazepine_ph",
    "PRJNA1013380": "PRJNA1013380_siena_microparticles",
    "PRJNA1018856": "PRJNA1018856_ancona_ibuprofen_paroxetine",
    "PRJNA1018482": "PRJNA1018482_ancona_four_pharmaceuticals",
    "PRJNA851736": "PRJNA851736_ancona_carbamazepine_valsartan",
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
    # Only end-of-exposure tag-seq contrasts are recorded; recovery fits stay in the analysis directories.
    assert all("end_of_exposure" in flags for flags in (CONTRASTS[s][2] for s in CONTRASTS if "tag_seq_3prime" in CONTRASTS[s][2]))
    assert "one_tank_per_treatment" in CONTRASTS["MGAL_METFORMIN_D30_RNASEQ_PRJNA1018482"][2]


def test_held_projects_have_no_records_but_explain_why():
    studies = [p.name for p in Path("registry/studies").glob("*.yaml")]
    for bioproject in HELD:
        assert not [name for name in studies if bioproject in name]
        assert not list(Path("data/harmonized").glob("*{}*".format(bioproject)))
        readme = Path("reports/analysis/{}/README.md".format(bioproject)).read_text()
        assert "AREE does not record this study" in readme
        assert Path("reports/analysis/{}/genotype_check.txt".format(bioproject)).exists()
    assert "cocaine_d28_1: ctl_d28_2 0.061" in Path("reports/analysis/PRJNA1018470/genotype_check.txt").read_text()


def test_pairwise_genotypes_list_a_repeated_animal_as_nearest(tmp_path, capsys):
    rng = np.random.default_rng(0)
    genotypes = rng.choice([0.0, 0.5, 1.0], size=(4, 200))
    genotypes[3] = genotypes[0]  # one animal sequenced twice, under another group's label
    paths = []
    for name, genotype in zip(["ctl_1", "ctl_2", "trt_1", "trt_2"], genotypes):
        counts = np.zeros((200, 4), dtype=np.int32)
        counts[:, 0] = np.round(40 * (1 - genotype))
        counts[:, 1] = np.round(40 * genotype)
        path = tmp_path / "{}.npz".format(name)
        np.savez_compressed(path, tx=counts)
        paths.append(str(path))
    compare_pairwise(paths, min_libraries=4, nearest_count=1)
    out = capsys.readouterr().out
    assert "ctl_1: nearest library trt_2 (0.000) is from another group" in out
    assert "  trt_2: ctl_1 0.000 (" in out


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
        method = TAG_SEQ_METHOD if "tag_seq_3prime" in CONTRASTS[study_id][2] else ANALYSIS_METHOD
        assert analysis_method(study_id) == method
        assert all(row["analysis_method"] == method for row in rows)
        significant = [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
        assert len(significant) == significant_count
        assert len([row for row in rows if row["mapping_confidence"] != "unresolved"]) == mapped_count
