"""Shared settings for Pycnopodia helianthoides records quantified against AUGUSTUS models.

scripts/prepare_phel_augustus_reference.py builds the reference for GCA_032158295.1 from the genome
authors' AUGUSTUS gene models (Dryad doi:10.5061/dryad.51c59zwfd); gene IDs are PHEL_51C59ZWFD_.
"""

from pathlib import Path

from aree.raw.augustus import augustus_annotations as _augustus_annotations


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCA_032158295.1-AUGUSTUS_doi:10.5061/dryad.51c59zwfd"
GENE_ID_PATTERN = r"PHEL_51C59ZWFD_g\d+"
MAPPING_EVIDENCE = "direct_gene_id_from_augustus_tx2gene"
TX2GENE = Path("data/reference/GCA_032158295.1/tx2gene.tsv")
ORTHOLOG_MAP = Path("data/mappings/orthologs/phel_to_mgigas_orthofinder_v6.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/phel_to_mgigas_orthofinder_v6_unique_targets.tsv")


def augustus_annotations(tx2gene_path):
    """One annotation row per AUGUSTUS gene, keyed by its PHEL_51C59ZWFD_ ID."""
    return _augustus_annotations(tx2gene_path, REFERENCE_RELEASE)
