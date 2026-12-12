"""Shared settings for Caligus rogercresseyi records quantified against the submitters' gene models.

scripts/prepare_crog_reference.py builds the reference for GCA_013387185.1 from the annotation the
submitters (Universidad de Concepción) deposited with the assembly; gene IDs are INSDC locus tags
(FKW44_*). Product names come from that GFF; most are "Uncharacterized protein" or "Hypothetical
protein".
"""

import gzip
from pathlib import Path


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCA_013387185.1-submitter_annotation"
GENE_ID_PATTERN = r"FKW44_\d{6}"
MAPPING_EVIDENCE = "direct_locus_tag_from_genbank_tx2gene"
TX2GENE = Path("data/reference/GCA_013387185.1/tx2gene.tsv")
GFF = Path("data/reference/GCA_013387185.1/source/GCA_013387185.1_ASM1338718v1_genomic.gff.gz")
ORTHOLOG_MAP = Path("data/mappings/orthologs/crog_to_mgigas_orthofinder_v6.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/crog_to_mgigas_orthofinder_v6_unique_targets.tsv")


def genbank_annotations(gff_path=GFF):
    """One annotation row per protein-coding locus tag, with the product name of its mRNA."""
    annotations = {}
    with gzip.open(gff_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "mRNA":
                continue
            attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            locus = attrs["locus_tag"]
            annotations[locus] = {
                "feature_id_standardized": locus,
                "gene_symbol": locus,
                "description": attrs.get("product", "").replace("%2C", ","),
                "gene_biotype": "protein_coding",
                "annotation_release": REFERENCE_RELEASE,
            }
    return annotations
