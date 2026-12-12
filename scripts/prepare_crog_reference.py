#!/usr/bin/env python3
"""Build the Caligus rogercresseyi reference: the submitters' gene models on GCA_013387185.1.

The sea louse C. rogercresseyi has a chromosome-level GenBank assembly (GCA_013387185.1,
ASM1338718v1; Gallardo-Escárate et al. 2021, Genomics 113:3666-3680, doi:10.1016/j.ygeno.2021.08.017)
annotated by the submitters (Universidad de Concepción), with no RefSeq annotation. NCBI distributes
that annotation with the assembly: 19,128 protein-coding genes (locus tags FKW44_*), one mRNA each.
The models are fragmentary: median protein length 94 aa, 8,995 mRNAs flagged partial, 73% single
exon, and the exons barely extend past the CDS (30,108 exon against 29,722 CDS features), so the
transcripts carry almost no UTR sequence. Gene IDs are the locus tags; transcript IDs are the
protein accessions (QQP*), so each transcript ties to its entry in protein.faa.

Every model is translated from the genome and compared with the deposited protein; the build stops
if any disagrees. Non-coding genes (348 tRNA, 38 rRNA) and the 6,271 genes of biotype "other"
(no mRNA) are not quantified; the genome serves as Salmon decoys.

Outputs in --reference-dir: transcripts.fa.gz, gentrome.fa.gz with decoys.txt, tx2gene.tsv,
proteins_longest.fa (one protein per locus tag, for OrthoFinder) and reference_manifest.json.
"""

import argparse
import gzip
import json
from pathlib import Path

from aree.raw.augustus import read_genome, translate_model, write_reference_outputs
from aree.raw.reference import download_artifact


ACCESSION = "GCA_013387185.1"
ASSEMBLY = "GCA_013387185.1_ASM1338718v1"
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/013/387/185/{}/".format(ASSEMBLY)
ARTIFACTS = {
    "genome": {"filename": ASSEMBLY + "_genomic.fna.gz", "md5": "9657c4ce21f405d3fb070693bf98f769"},
    "gff": {"filename": ASSEMBLY + "_genomic.gff.gz", "md5": "8af6a612bcfee7db050509fd24695abf"},
    "protein": {"filename": ASSEMBLY + "_protein.faa.gz", "md5": "dc1484a9e20479afa358ee4193bc1b37"},
}
EXPECTED_GENES = 19128


def _attributes(text):
    return dict(item.split("=", 1) for item in text.strip().split(";") if "=" in item)


def read_gff(path):
    """Return transcript models keyed by protein accession (one mRNA per protein-coding gene)."""
    mrna_gene, gene_locus, models = {}, {}, {}
    rows = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            attrs = _attributes(fields[8])
            if fields[2] == "gene" and attrs.get("gene_biotype") == "protein_coding":
                gene_locus[attrs["ID"]] = attrs["locus_tag"]
            elif fields[2] == "mRNA":
                mrna_gene[attrs["ID"]] = attrs["Parent"]
            rows.append((fields, attrs))
    by_mrna = {}
    for fields, attrs in rows:
        if fields[2] not in ("exon", "CDS") or attrs.get("Parent") not in mrna_gene:
            continue
        model = by_mrna.setdefault(attrs["Parent"], {"intervals": [], "cds": [], "seqid": fields[0],
                                                     "strand": fields[6], "protein": None,
                                                     "gene": gene_locus[mrna_gene[attrs["Parent"]]]})
        interval = (int(fields[3]), int(fields[4]))
        if fields[2] == "exon":
            model["intervals"].append(interval)
        else:
            model["cds"].append(interval + (int(fields[7]),))
            model["protein"] = attrs["protein_id"]
    for model in by_mrna.values():
        if model["protein"] is None:
            raise ValueError("mRNA without CDS for {}".format(model["gene"]))
        if not model["intervals"]:
            model["intervals"] = [(start, end) for start, end, _ in model["cds"]]
        models[model["protein"]] = model
    return models


def read_proteins(path):
    proteins, name, chunks = {}, None, []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    proteins[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name:
        proteins[name] = "".join(chunks)
    return proteins


def check_translations(models, genome_path, protein_path):
    """Compare each model's translation with the deposited protein; returns the mismatches.

    Partial models with an incomplete first codon may differ in their first residue only, and NCBI
    writes X where the genome has an ambiguous base; both are tolerated. A model cut off at its 3'
    end can also end in two bases of a codon whose amino acid they already fix (AC? = T, GT? = V,
    CT? = L, ...); NCBI translates that residue and translate_model does not, so one extra trailing
    residue in the deposited protein is tolerated too.
    """
    genome = read_genome(genome_path)
    proteins = read_proteins(protein_path)
    mismatches = []
    for accession, model in models.items():
        expected = proteins.get(accession)
        observed = translate_model(genome[model["seqid"]], model)
        if expected is not None and len(expected) == len(observed) + 1:
            expected = expected[:-1]
        if expected is None or len(observed) != len(expected):
            mismatches.append(accession)
            continue
        diffs = [i for i, (a, b) in enumerate(zip(observed, expected)) if a != b and "X" not in (a, b)]
        if diffs and diffs != [0]:
            mismatches.append(accession)
    return mismatches


def build(reference_dir, mirror_dir=None):
    reference_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for key, artifact in ARTIFACTS.items():
        spec = dict(artifact, url=BASE_URL + artifact["filename"])
        paths[key] = download_artifact(spec, reference_dir / "source" / artifact["filename"], mirror_dir)
    models = read_gff(paths["gff"])
    genes = {model["gene"] for model in models.values()}
    if len(genes) != EXPECTED_GENES or len(models) != EXPECTED_GENES:
        raise ValueError("expected {} genes with one mRNA each, found {} genes and {} mRNAs".format(
            EXPECTED_GENES, len(genes), len(models)))
    mismatches = check_translations(models, paths["genome"], paths["protein"])
    if mismatches:
        raise ValueError("{} models do not translate to their deposited protein, e.g. {}".format(
            len(mismatches), mismatches[:5]))
    outputs = write_reference_outputs(models, paths["genome"], reference_dir,
                                      gene_sort_key=lambda gene: gene, transcript_sort_key=lambda tx: (models[tx]["gene"], tx))
    manifest = {
        "accession": ACCESSION,
        "species": "Caligus rogercresseyi",
        "species_code": "crog",
        "annotation_source": "Submitter annotation distributed with {} (Universidad de Concepción); "
                             "gene IDs are locus tags FKW44_*, transcript IDs protein accessions".format(ASSEMBLY),
        "genome_md5": ARTIFACTS["genome"]["md5"],
        "annotation_md5": ARTIFACTS["gff"]["md5"],
        "protein_md5": ARTIFACTS["protein"]["md5"],
        "translation_mismatches": len(mismatches),
        **outputs,
    }
    (reference_dir / "reference_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference") / ACCESSION)
    parser.add_argument("--mirror-dir", type=Path, help="local directory holding the NCBI files")
    args = parser.parse_args()
    manifest = build(args.reference_dir, args.mirror_dir)
    print("{genes} genes, {transcripts} transcripts ({transcripts_with_internal_stop} with an internal stop)".format(
        **manifest))


if __name__ == "__main__":
    main()
