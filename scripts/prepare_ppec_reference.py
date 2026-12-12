#!/usr/bin/env python3
"""Build the Patiria pectinifera reference: the genome authors' MAKER gene models on GCA_029964075.1.

The blue bat star P. pectinifera has a chromosome-level GenBank assembly (GCA_029964075.1, Ppec_1.0;
Jung et al. 2023, Sci Data 10:631, doi:10.1038/s41597-023-02508-1) with no RefSeq annotation. The
authors' MAKER annotation (40,468 genes, 42,372 mRNAs; BUSCO 98.5% complete on the genome) is on
figshare (doi:10.6084/m9.figshare.23118647.v2) as a 4.7 GB GFF with evidence alignments and as CDS
and protein FASTA. The GFF uses the pre-submission scaffold names (HiC_scaffold_*), so this build
quantifies against the authors' CDS sequences directly and uses the GenBank genome only as Salmon
decoys. Transcripts therefore carry no UTRs: reads from UTRs fall on the decoys and are not counted.

Gene IDs are the MAKER gene names (transcript ID minus its "-mRNA-N" suffix) prefixed with PPEC_, since
MAKER names (maker-/snap-/augustus-/genemark-HiC_scaffold_*) are not unique across genomes; transcript
IDs keep the authors' names. Every CDS is translated
and compared with the authors' protein; the build stops if any disagrees.

Outputs in --reference-dir: transcripts.fa.gz, gentrome.fa.gz with decoys.txt, tx2gene.tsv,
proteins_longest.fa (one protein per gene, for OrthoFinder) and reference_manifest.json.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

from aree.raw.augustus import CODON_TABLE, write_fasta
from aree.raw.reference import build_gentrome, download_artifact


ACCESSION = "GCA_029964075.1"
ASSEMBLY = "GCA_029964075.1_Ppec_1.0"
NCBI_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/029/964/075/{}/".format(ASSEMBLY)
FIGSHARE_DOI = "10.6084/m9.figshare.23118647.v2"
ARTIFACTS = {
    "genome": {"filename": ASSEMBLY + "_genomic.fna.gz", "md5": "93b85c6483c93c1b2b1b4ae3642ed8e8",
               "url": NCBI_URL + ASSEMBLY + "_genomic.fna.gz"},
    "cds": {"filename": "Ppec_cds.fna", "md5": "2443eef21d7255eff55a37abacd955b5",
            "url": "https://ndownloader.figshare.com/files/40839164"},
    "protein": {"filename": "Ppec_cds.faa", "md5": "c72cff3f8771f9959792e6f37f55239a",
                "url": "https://ndownloader.figshare.com/files/40839167"},
}
EXPECTED_GENES = 40468
EXPECTED_TRANSCRIPTS = 42372
GENE_FROM_TRANSCRIPT = re.compile(r"-mRNA-\d+$")
GENE_PREFIX = "PPEC_"


def gene_id(transcript_id):
    return GENE_PREFIX + GENE_FROM_TRANSCRIPT.sub("", transcript_id)


def read_fasta(path):
    records, name, chunks = {}, None, []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    records[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name:
        records[name] = "".join(chunks)
    return records


def translate(cds):
    cds = cds.upper()
    return "".join(CODON_TABLE.get(cds[i:i + 3], "X") for i in range(0, len(cds) - 2, 3))


def protein_mismatches(cds, proteins):
    """Transcripts whose CDS does not translate to the authors' protein (a terminal stop is ignored)."""
    bad = []
    for name, seq in cds.items():
        observed = translate(seq).rstrip("*")
        expected = proteins.get(name, "").rstrip("*")
        if observed != expected:
            bad.append(name)
    return bad


def build(reference_dir, mirror_dir=None):
    reference_dir = Path(reference_dir)
    reference_dir.mkdir(parents=True, exist_ok=True)
    paths = {key: download_artifact(spec, reference_dir / "source" / spec["filename"], mirror_dir)
             for key, spec in ARTIFACTS.items()}
    cds = read_fasta(paths["cds"])
    proteins = read_fasta(paths["protein"])
    genes = {gene_id(name) for name in cds}
    if len(cds) != EXPECTED_TRANSCRIPTS or len(genes) != EXPECTED_GENES or set(cds) != set(proteins):
        raise ValueError("expected {} genes and {} mRNAs with matching proteins, found {} and {}".format(
            EXPECTED_GENES, EXPECTED_TRANSCRIPTS, len(genes), len(cds)))
    mismatches = protein_mismatches(cds, proteins)
    if mismatches:
        raise ValueError("{} CDS do not translate to their protein, e.g. {}".format(len(mismatches), mismatches[:5]))

    order = sorted(cds, key=lambda name: (gene_id(name), name))
    write_fasta([(name, cds[name]) for name in order], reference_dir / "transcripts.fa.gz")
    longest = {}
    with (reference_dir / "tx2gene.tsv").open("w", encoding="utf-8") as handle:
        handle.write("transcript_id\tgene_id\n")
        for name in order:
            gene = gene_id(name)
            handle.write("{}\t{}\n".format(name, gene))
            protein = proteins[name].rstrip("*")
            if gene not in longest or len(protein) > len(longest[gene]):
                longest[gene] = protein
    write_fasta([(gene, longest[gene]) for gene in sorted(longest)], reference_dir / "proteins_longest.fa")
    build_gentrome(reference_dir / "transcripts.fa.gz", paths["genome"],
                   reference_dir / "gentrome.fa.gz", reference_dir / "decoys.txt")
    manifest = {
        "accession": ACCESSION,
        "species": "Patiria pectinifera",
        "species_code": "ppec",
        "annotation_source": "Authors' MAKER annotation (Jung et al. 2023), figshare doi:{} "
                             "Ppec_cds.fna/Ppec_cds.faa; gene IDs are PPEC_ plus the MAKER gene name".format(FIGSHARE_DOI),
        "genome_md5": ARTIFACTS["genome"]["md5"],
        "annotation_md5": ARTIFACTS["cds"]["md5"],
        "protein_md5": ARTIFACTS["protein"]["md5"],
        "translation_mismatches": len(mismatches),
        "genes": len(longest),
        "transcripts": len(order),
        "transcripts_with_internal_stop": sum("*" in proteins[name].rstrip("*") for name in order),
        "proteins_longest_md5": hashlib.md5((reference_dir / "proteins_longest.fa").read_bytes()).hexdigest(),
    }
    (reference_dir / "reference_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference") / ACCESSION)
    parser.add_argument("--mirror-dir", type=Path, help="local directory holding the source files")
    args = parser.parse_args()
    manifest = build(args.reference_dir, args.mirror_dir)
    print("{genes} genes, {transcripts} transcripts ({transcripts_with_internal_stop} with an internal stop)".format(
        **manifest))


if __name__ == "__main__":
    main()
