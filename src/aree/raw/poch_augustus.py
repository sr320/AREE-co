"""Shared settings for Pisaster ochraceus records quantified against the authors' AUGUSTUS models.

scripts/prepare_poch_augustus_reference.py builds the reference for GCA_010994315.2 from the
Ruiz-Ramos et al. (2020) AUGUSTUS gene models (Dryad doi:10.6071/M3ND50); gene IDs are POCH_M3ND50_.
"""

from pathlib import Path

from aree.raw.augustus import augustus_annotations as _augustus_annotations


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCA_010994315.2-AUGUSTUS_doi:10.6071/M3ND50"
GENE_ID_PATTERN = r"POCH_M3ND50_g\d+"
MAPPING_EVIDENCE = "direct_gene_id_from_augustus_tx2gene"
TX2GENE = Path("data/reference/GCA_010994315.2/tx2gene.tsv")
ORTHOLOG_MAP = Path("data/mappings/orthologs/poch_to_mgigas_orthofinder_v5.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/poch_to_mgigas_orthofinder_v5_unique_targets.tsv")


def augustus_annotations(tx2gene_path):
    """One annotation row per AUGUSTUS gene, keyed by its POCH_M3ND50_ ID."""
    return _augustus_annotations(tx2gene_path, REFERENCE_RELEASE)
