import csv
import gzip

from scripts.prepare_apur_evidence import CONTRASTS, REFERENCE_RELEASE, prepare, write_unique_target_mapping


def test_apur_records_export_airra_ids_with_cross_species_flags(tmp_path):
    assert {spec["study_id"] for spec in CONTRASTS.values()} == {
        "APUR_VIBRIO_RESIST_RNASEQ_PRJNA891447", "APUR_VSPLENDIDUS_RNASEQ_PRJNA494400",
    }
    results = tmp_path / "results.tsv"
    results.write_text(
        "feature_id_standardized\tlog2FoldChange\tlfcSE\tpvalue\tpadj\n"
        "NCBI:GeneID:138321367\t-3.5\t0.3\t1e-30\t2e-26\n"
    )
    gff = tmp_path / "reference.gff.gz"
    with gzip.open(gff, "wt") as handle:
        handle.write(
            "chr1\tRefSeq\tgene\t1\t10\t.\t+\t.\t"
            "ID=gene-A;Dbxref=GeneID:138321367;Name=A;description=alpha;gene=A;gene_biotype=protein_coding\n"
        )
    for contrast, spec in CONTRASTS.items():
        processed = tmp_path / "{}.tsv".format(contrast)
        annotations = tmp_path / "{}_annotations.tsv".format(contrast)
        prepare(contrast, results, gff, processed, tmp_path / "mapping.tsv", annotations)
        row = list(csv.DictReader(processed.open(), delimiter="\t"))[0]
        assert row["sample_comparison"] == spec["sample_comparison"]
        flags = set(row["quality_flags"].split(";"))
        assert {"cross_species_reference_airra", "orthology_mapped_to_mgigas", "fdr_lt_0.05"} <= flags
        assert any(flag.startswith("dependence_group=") for flag in flags)
        annotation = list(csv.DictReader(annotations.open(), delimiter="\t"))[0]
        assert annotation["annotation_release"] == REFERENCE_RELEASE


def test_unique_target_map_drops_shared_oyster_targets(tmp_path):
    ortholog_map = tmp_path / "airra_to_mgigas.tsv"
    ortholog_map.write_text(
        "feature_id_original\tfeature_id_standardized\tmapping_confidence\n"
        "NCBI:GeneID:1\tNCBI:GeneID:101\tone-to-one ortholog\n"
        "NCBI:GeneID:2\tNCBI:GeneID:102\tmany-to-one ortholog\n"
        "NCBI:GeneID:3\tNCBI:GeneID:102\tmany-to-one ortholog\n"
        "NCBI:GeneID:4\tNCBI:GeneID:103\tone-to-many ortholog\n"
        "NCBI:GeneID:5\tNCBI:GeneID:103\tone-to-many ortholog\n"
        "NCBI:GeneID:6\tNCBI:GeneID:104\tone-to-many ortholog\n"
        "NCBI:GeneID:7\tNCBI:GeneID:105\tinferred\n"
    )
    out = tmp_path / "unique.tsv"
    assert write_unique_target_mapping(ortholog_map, out) == 2
    kept = [row["feature_id_original"] for row in csv.DictReader(out.open(), delimiter="\t")]
    assert kept == ["NCBI:GeneID:1", "NCBI:GeneID:6"]


def test_committed_apur_evidence_has_one_row_per_oyster_gene():
    import pandas as pd

    for spec in CONTRASTS.values():
        table = pd.read_csv("data/harmonized/{}.tsv".format(spec["study_id"]), sep="\t",
                            usecols=["feature_id_standardized", "mapping_confidence", "species"])
        assert table["feature_id_standardized"].is_unique
        assert set(table["mapping_confidence"]) == {"one-to-one ortholog", "one-to-many ortholog", "unresolved"}
        assert set(table["species"]) == {"Argopecten purpuratus"}
