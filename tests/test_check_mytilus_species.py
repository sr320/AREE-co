import importlib.util
from pathlib import Path

SPEC = importlib.util.spec_from_file_location(
    "check_mytilus_species", Path(__file__).resolve().parents[1] / "scripts" / "check_mytilus_species.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def sam(read, flag, ref, score, mismatches, cigar="100M"):
    return "\t".join([read, str(flag), ref, "1", "0", cigar, "*", "0", "0", "*", "*", f"NM:i:{mismatches}", f"AS:i:{score}"])


def test_mito_counts_ties_and_strict_winners():
    species = {"g": "galloprovincialis", "e": "edulis", "c": "coruscus"}
    lines = ["@SQ", sam("r1", 0, "g", 200, 0), sam("r1", 256, "e", 200, 0), sam("r2", 0, "g", 200, 0),
             sam("r2", 256, "e", 180, 2), sam("r3", 0, "c", 190, 1), sam("r4", 4, "*", 0, 0)]
    row = MODULE.mito_summary(MODULE.best_scores(lines, species))
    assert row["mito_reads"] == 3
    assert row["mito_tied"] == row["mito_galloprovincialis"] == row["mito_coruscus"] == "0.3333"
    assert row["mito_edulis"] == "0.0000"


def test_nuclear_share_ignores_ties_and_short_alignments():
    mgal = MODULE.best_scores([sam("a", 0, "x", 200, 0), sam("b", 0, "x", 200, 0), sam("c", 0, "x", 100, 0, "50M50S")])
    medu = MODULE.best_scores([sam("a", 0, "y", 180, 2), sam("b", 0, "y", 200, 0), sam("c", 0, "y", 90, 1)])
    row = MODULE.nuclear_summary(mgal, medu)
    assert (row["nuclear_reads_in_both"], row["nuclear_reads_decided"]) == (2, 1)
    assert row["nuclear_mgal_share_of_decided"] == "1.0000"
    assert (row["identity_mgal"], row["identity_medu"]) == ("100.00", "99.00")


def test_empty_library_gives_blanks():
    assert MODULE.mito_summary({})["mito_edulis"] == ""
    assert MODULE.nuclear_summary({}, {})["nuclear_mgal_share_of_decided"] == ""
