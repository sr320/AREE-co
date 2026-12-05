import re
from collections import Counter

from aree.raw.fastq import run_mates
from scripts.prepare_prjna821257_fastqs import CONTRASTS, EXCLUDED_SAMPLES, REFERENCE, contrast_rows, load_manifest


MANIFEST = "data/manifests/APLA_CAPTIVITY_RNASEQ_PRJNA821257_runs.tsv"


def test_conditions_match_library_names():
    for row in load_manifest(MANIFEST):
        assert run_mates(row) == ("1",)
        assert row["fastq_1"].startswith("https://ftp.sra.ebi.ac.uk/") and len(row["fastq_1_md5"]) == 32
        captive = re.fullmatch(r"Co_(\d+)_([FU])_(0|15|30)_\d{4}", row["library_name"])
        if captive:
            animal, feed, day = captive.groups()
            assert row["condition"] == "captive_day" + day and row["day"] == day
            assert row["replicate"] == "a" + animal and row["animal"] == "captive_" + animal
            assert row["feeding"] == {"F": "fed", "U": "unfed"}[feed]
        else:
            season = re.fullmatch(r"Co_([SW])_[FMX]_[DL]_\d{4}", row["library_name"]).group(1)
            assert row["condition"] == {"S": "wild_summer", "W": "wild_winter"}[season]


def test_each_captive_animal_is_sampled_once_per_day_with_fixed_feeding():
    captive = [row for row in load_manifest(MANIFEST) if row["setting"] == "aquarium"]
    assert Counter(row["animal"] for row in captive) == {animal: 3 for animal in {row["animal"] for row in captive}}
    assert len({row["animal"] for row in captive}) == 8
    feeding = {}
    for row in captive:
        assert feeding.setdefault(row["animal"], row["feeding"]) == row["feeding"]
    assert Counter(feeding.values()) == {"fed": 4, "unfed": 4}


def test_contrasts_hold_independent_animals_against_summer_wild():
    rows = load_manifest(MANIFEST)
    for test in CONTRASTS:
        for excluded in (None, set()):
            subset = contrast_rows(rows, test, excluded=excluded)
            assert {row["condition"] for row in subset} == {REFERENCE, test}
            assert len({row["animal"] for row in subset}) == len(subset)
        assert len(contrast_rows(rows, test, excluded=set())) == 21
    assert all(name.rsplit("_", 1)[0] in (REFERENCE, *CONTRASTS) for name in EXCLUDED_SAMPLES)
