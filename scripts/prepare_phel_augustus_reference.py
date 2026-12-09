#!/usr/bin/env python3
"""Build the Pycnopodia helianthoides reference: AUGUSTUS gene models on GCA_032158295.1.

P. helianthoides has a chromosome-level GenBank assembly (GCA_032158295.1, ASM3215829v1; Schiebelhut
et al. 2024, J Hered) with no RefSeq annotation. The genome authors deposited AUGUSTUS gene models
on Dryad (doi:10.5061/dryad.51c59zwfd, augustus.hints.gtf). Crandall et al. (2026, Ecol Evol,
doi:10.1002/ece3.74379) renamed its 22 chromosomes to their GenBank accessions and dropped the
unplaced scaffolds (analyses/12-fix-gff/mod_augustus.gtf in grace-ac/paper-pycno-sswd-2021-2022,
archived as Zenodo doi:10.5281/zenodo.14728718); that file is fetched at a pinned commit and its
sha-256 checked. The 1,581 unplaced scaffolds (5% of the assembly) carry no models and serve only as
Salmon decoys.

AUGUSTUS models have no UTRs, so each transcript is its spliced CDS (start and stop codons
included). Gene and transcript IDs are prefixed PHEL_51C59ZWFD_ so they cannot be mistaken for
NCBI GeneIDs.

Outputs in --reference-dir: genomic.gtf.gz (prefixed models), transcripts.fa.gz, gentrome.fa.gz with
decoys.txt, tx2gene.tsv, proteins_longest.fa (longest protein per gene, headed by gene ID, for
OrthoFinder) and reference_manifest.json.
"""

import argparse
import gzip
import json
from pathlib import Path

from aree.raw.augustus import CODING_FEATURES, write_reference_outputs
from aree.raw.reference import _sha256sum, download_artifact


ACCESSION = "GCA_032158295.1"
ASSEMBLY_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/032/158/295/GCA_032158295.1_ASM3215829v1/"
GENOME = {
    "filename": "GCA_032158295.1_ASM3215829v1_genomic.fna.gz",
    "url": ASSEMBLY_BASE + "GCA_032158295.1_ASM3215829v1_genomic.fna.gz",
    "bytes": 150791598,
    "md5": "64af557df0ef6e29e425ebd2ea839d64",
}
REPO_COMMIT = "e356e219e63111948c9c864143905eb0bf55ff8a"
GTF_URL = ("https://raw.githubusercontent.com/grace-ac/paper-pycno-sswd-2021-2022/{}/"
           "analyses/12-fix-gff/mod_augustus.gtf".format(REPO_COMMIT))
GTF_SHA256 = "3e000a53441cfca1adf661b3d1a1111b320c9941e47b27c44ce4a0aa8769e56d"
DRYAD_DOI = "10.5061/dryad.51c59zwfd"
EXPECTED_GENES = 23464
EXPECTED_TRANSCRIPTS = 25831
ID_PREFIX = "PHEL_51C59ZWFD_"


def _gtf_attributes(text):
    attrs = {}
    for item in text.strip().split(";"):
        item = item.strip()
        if item:
            key, _, value = item.partition(" ")
            attrs[key] = value.strip('"')
    return attrs


def read_gtf(path):
    """Return (rows, models): GTF rows with prefixed IDs, and transcript models keyed by prefixed ID.

    AUGUSTUS writes bare IDs in column 9 of gene and transcript lines (g37, g37.t1) and
    `transcript_id ...; gene_id ...;` on the others.
    """
    rows, models = [], {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("malformed GTF line: {!r}".format(line))
            out = list(fields)
            if fields[2] == "gene":
                out[8] = 'gene_id "{}{}";'.format(ID_PREFIX, fields[8].strip())
            elif fields[2] == "transcript":
                transcript = fields[8].strip()
                gene = transcript.rsplit(".t", 1)[0]
                out[8] = 'transcript_id "{0}{1}"; gene_id "{0}{2}";'.format(ID_PREFIX, transcript, gene)
                models.setdefault(ID_PREFIX + transcript, {"intervals": [], "cds": []}).update(
                    gene=ID_PREFIX + gene, seqid=fields[0], strand=fields[6])
            else:
                attrs = _gtf_attributes(fields[8])
                out[8] = 'transcript_id "{0}{1}"; gene_id "{0}{2}";'.format(
                    ID_PREFIX, attrs["transcript_id"], attrs["gene_id"])
            rows.append(out)
    for fields in rows:
        if fields[2] not in CODING_FEATURES:
            continue
        model = models[_gtf_attributes(fields[8])["transcript_id"]]
        interval = (int(fields[3]), int(fields[4]))
        model["intervals"].append(interval)
        if fields[2] == "CDS":
            model["cds"].append(interval + (int(fields[7]),))
    return rows, models


def _gene_sort_key(gene_id):
    return int(gene_id[len(ID_PREFIX) + 1:])


def _transcript_sort_key(transcript_id):
    gene, _, isoform = transcript_id.rpartition(".t")
    return (_gene_sort_key(gene), int(isoform))


def build(reference_dir, gtf_path=None, mirror_dir=None):
    reference_dir.mkdir(parents=True, exist_ok=True)
    if gtf_path is None:
        gtf_path = download_artifact({"filename": "mod_augustus.gtf", "url": GTF_URL, "sha256": GTF_SHA256},
                                     reference_dir / "source" / "mod_augustus.gtf", mirror_dir)
    if _sha256sum(Path(gtf_path)) != GTF_SHA256:
        raise ValueError("{} is not mod_augustus.gtf at commit {} (sha-256 mismatch)".format(gtf_path, REPO_COMMIT))
    genome_path = download_artifact(GENOME, reference_dir / "genomic.fna.gz", mirror_dir)

    rows, models = read_gtf(gtf_path)
    genes = {model["gene"] for model in models.values()}
    if (len(genes), len(models)) != (EXPECTED_GENES, EXPECTED_TRANSCRIPTS):
        raise ValueError("expected {} genes and {} transcripts, found {} and {}".format(
            EXPECTED_GENES, EXPECTED_TRANSCRIPTS, len(genes), len(models)))
    with gzip.open(reference_dir / "genomic.gtf.gz", "wt", encoding="utf-8") as handle:
        handle.write("# AUGUSTUS models from Dryad doi:{} (chromosomes renamed to GenBank by Crandall et al.), "
                     "IDs prefixed by scripts/prepare_phel_augustus_reference.py\n".format(DRYAD_DOI))
        for fields in rows:
            handle.write("\t".join(fields) + "\n")

    outputs = write_reference_outputs(models, genome_path, reference_dir, _gene_sort_key, _transcript_sort_key)
    manifest = {
        "accession": ACCESSION,
        "species": "Pycnopodia helianthoides",
        "species_code": "phel",
        "annotation_source": "Dryad doi:{} augustus.hints.gtf, chromosomes renamed in grace-ac/"
                             "paper-pycno-sswd-2021-2022@{} analyses/12-fix-gff/mod_augustus.gtf".format(
                                 DRYAD_DOI, REPO_COMMIT[:7]),
        "annotation_sha256": GTF_SHA256,
        "genome_md5": GENOME["md5"],
        **outputs,
    }
    (reference_dir / "reference_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference") / ACCESSION)
    parser.add_argument("--gtf", type=Path, help="mod_augustus.gtf already on disk (default: fetch it)")
    parser.add_argument("--mirror-dir", type=Path, help="local directory holding the NCBI genome")
    args = parser.parse_args()
    manifest = build(args.reference_dir, args.gtf, args.mirror_dir)
    print("{genes} genes, {transcripts} transcripts ({transcripts_with_internal_stop} with an internal stop)".format(
        **manifest))


if __name__ == "__main__":
    main()
