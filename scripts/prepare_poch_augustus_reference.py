#!/usr/bin/env python3
"""Build the Pisaster ochraceus reference: the authors' AUGUSTUS gene models on GCA_010994315.2.

P. ochraceus has a chromosome-level GenBank assembly (GCA_010994315.2, ASM1099431v2) but no RefSeq
annotation. Ruiz-Ramos et al. (2020, Mol Ecol, doi:10.1111/mec.15386) annotated it with BRAKER and
deposited the AUGUSTUS gene models on Dryad (doi:10.6071/M3ND50, augustus.hints.gff3: 21,777 genes,
23,951 transcripts). Dryad's file API now needs a token, so the GFF is downloaded by hand from the
dataset page and passed with --gff; its sha-256 is checked against the one Dryad lists.

The GFF names scaffolds by their HiRise names (Sc28pcJ_*); the GenBank assembly report gives each
one's GenBank accession, which this script uses as the sequence name. On 12 of the 13 chromosomes
the gene models translate cleanly against GCA_010994315.2 (under 1% of transcripts with an internal
stop). Chromosome XII (Sc28pcJ_1844, CM021537.1) is the exception: its models sit 530 bp downstream
of where v2 has them, consistently along the whole chromosome, so v2 lost 530 bp at the start of
XII relative to the sequence that was annotated. Shifting XII by -530 bp brings it to the same
translation rate as the rest; the two genes that then fall outside the chromosome (g7660, g8980)
are dropped.

AUGUSTUS models have no UTRs, so each transcript is its spliced CDS (start and stop codons
included). Gene and transcript IDs are prefixed POCH_M3ND50_ so they cannot be mistaken for NCBI
GeneIDs; the prefix has no colon because OrthoFinder gene trees do not tolerate one.

Outputs in --reference-dir: genomic.gff.gz (lifted and renamed GFF3), transcripts.fa.gz,
gentrome.fa.gz with decoys.txt (genome as Salmon decoys), tx2gene.tsv, proteins_longest.fa (the
longest protein per gene, headed by gene ID, for OrthoFinder), and reference_manifest.json.
"""

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from aree.raw.reference import _sha256sum, build_gentrome, download_artifact


ACCESSION = "GCA_010994315.2"
ASSEMBLY_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/010/994/315/GCA_010994315.2_ASM1099431v2/"
GENOME = {
    "filename": "GCA_010994315.2_ASM1099431v2_genomic.fna.gz",
    "url": ASSEMBLY_BASE + "GCA_010994315.2_ASM1099431v2_genomic.fna.gz",
    "bytes": 115888151,
    "md5": "f954259695bc6e40cfa1dac1e40ef02b",
}
ASSEMBLY_REPORT = {
    "filename": "GCA_010994315.2_ASM1099431v2_assembly_report.txt",
    "url": ASSEMBLY_BASE + "GCA_010994315.2_ASM1099431v2_assembly_report.txt",
    "bytes": 181751,
    "md5": "84adc8a368dc61f346eb07ad8c3ad1c5",
}
DRYAD_GFF_SHA256 = "f4dd361c54aa04de1505bc941cfab59470b2ba55ae2d0d660b749b619e60072e"
DRYAD_DOI = "10.6071/M3ND50"
EXPECTED_GENES = 21777
EXPECTED_TRANSCRIPTS = 23951
# Offsets that move a scaffold's GFF coordinates onto GCA_010994315.2.
OFFSETS = {"Sc28pcJ_1844": -530}
EXPECTED_DROPPED_GENES = {"g7660", "g8980"}
ID_PREFIX = "POCH_M3ND50_"
CODING_FEATURES = {"CDS", "start_codon", "stop_codon"}

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def read_assembly_report(path):
    """Map the leading part of each Sequence-Name (Sc28pcJ_649;HRSCAF=705 -> Sc28pcJ_649) to (GenBank accession, length)."""
    names = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            short = fields[0].split(";")[0]
            if short in names:
                raise ValueError("duplicate sequence name in assembly report: {}".format(short))
            names[short] = (fields[4], int(fields[8]))
    return names


def read_genome(path):
    seqs, name, chunks = {}, None, []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def _attributes(text):
    return dict(item.split("=", 1) for item in text.strip().split(";") if "=" in item)


def _format_attributes(attrs):
    return ";".join("{}={}".format(key, value) for key, value in attrs.items())


def lift_gff(gff_path, names, offsets=OFFSETS):
    """Rename scaffolds to GenBank accessions, apply offsets, and drop genes that leave their sequence.

    Returns (records, dropped_genes): records are GFF field lists with POCH_M3ND50_ IDs.
    """
    rows = []
    with Path(gff_path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] not in names:
                raise ValueError("GFF scaffold {} is not in the assembly report".format(fields[0]))
            rows.append(fields)

    gene_of = {}
    for fields in rows:
        attrs = _attributes(fields[8])
        if fields[2] == "mRNA":
            gene_of[attrs["ID"]] = attrs["Parent"]

    def owning_gene(fields):
        attrs = _attributes(fields[8])
        if fields[2] == "gene":
            return attrs["ID"]
        if fields[2] == "mRNA":
            return attrs["Parent"]
        return gene_of[attrs["Parent"]]

    dropped = set()
    for fields in rows:
        offset = offsets.get(fields[0], 0)
        start, end = int(fields[3]) + offset, int(fields[4]) + offset
        if start < 1 or end > names[fields[0]][1]:
            dropped.add(owning_gene(fields))

    records = []
    for fields in rows:
        if owning_gene(fields) in dropped:
            continue
        offset = offsets.get(fields[0], 0)
        attrs = _attributes(fields[8])
        for key in ("ID", "Parent", "Name"):
            if key in attrs:
                attrs[key] = ID_PREFIX + attrs[key]
        if fields[2] == "mRNA":
            attrs["gene_id"] = attrs["Parent"]
        out = list(fields)
        out[0] = names[fields[0]][0]
        out[3] = str(int(fields[3]) + offset)
        out[4] = str(int(fields[4]) + offset)
        out[8] = _format_attributes(attrs)
        records.append(out)
    return records, dropped


def transcript_models(records):
    """Collect, per transcript, its gene, strand, sequence, coding intervals and first-CDS phase."""
    models = {}
    for fields in records:
        attrs = _attributes(fields[8])
        if fields[2] == "mRNA":
            models.setdefault(attrs["ID"], {"intervals": [], "cds": []}).update(
                gene=attrs["Parent"], seqid=fields[0], strand=fields[6])
    for fields in records:
        if fields[2] not in CODING_FEATURES:
            continue
        model = models[_attributes(fields[8])["Parent"]]
        interval = (int(fields[3]), int(fields[4]))
        model["intervals"].append(interval)
        if fields[2] == "CDS":
            model["cds"].append(interval + (int(fields[7]),))
    return models


def _merge(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def spliced_sequence(genome_seq, intervals, strand):
    seq = "".join(genome_seq[start - 1:end] for start, end in _merge(intervals))
    return seq.translate(_COMPLEMENT)[::-1] if strand == "-" else seq


def translate_model(genome_seq, model):
    """Translate the CDS from the phase of its 5'-most segment; a trailing stop codon is removed."""
    cds = sorted(model["cds"], key=lambda item: item[0], reverse=model["strand"] == "-")
    nucleotides = spliced_sequence(genome_seq, [(start, end) for start, end, _ in cds], model["strand"])
    phase = cds[0][2]
    protein = "".join(CODON_TABLE.get(nucleotides[i:i + 3], "X") for i in range(phase, len(nucleotides) - 2, 3))
    return protein[:-1] if protein.endswith("*") else protein


def write_fasta(entries, path, width=60):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(">{}\n".format(name))
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")


def _gene_sort_key(gene_id):
    return int(gene_id[len(ID_PREFIX) + 1:])


def _transcript_sort_key(transcript_id):
    gene, _, isoform = transcript_id.rpartition(".t")
    return (_gene_sort_key(gene), int(isoform))


def build(gff_path, reference_dir, mirror_dir=None):
    reference_dir.mkdir(parents=True, exist_ok=True)
    if _sha256sum(gff_path) != DRYAD_GFF_SHA256:
        raise ValueError("{} is not the Dryad {} augustus.hints.gff3 (sha-256 mismatch)".format(gff_path, DRYAD_DOI))
    report = download_artifact(ASSEMBLY_REPORT, reference_dir / ASSEMBLY_REPORT["filename"], mirror_dir)
    genome_path = download_artifact(GENOME, reference_dir / "genomic.fna.gz", mirror_dir)

    names = read_assembly_report(report)
    records, dropped = lift_gff(gff_path, names)
    if dropped != EXPECTED_DROPPED_GENES:
        raise ValueError("expected to drop {}, dropped {}".format(sorted(EXPECTED_DROPPED_GENES), sorted(dropped)))

    with gzip.open(reference_dir / "genomic.gff.gz", "wt", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        handle.write("# AUGUSTUS models from Dryad doi:{} lifted onto {} by "
                     "scripts/prepare_poch_augustus_reference.py\n".format(DRYAD_DOI, ACCESSION))
        for fields in records:
            handle.write("\t".join(fields) + "\n")

    genome = read_genome(genome_path)
    models = transcript_models(records)
    genes = {model["gene"] for model in models.values()}
    if len(genes) != EXPECTED_GENES - len(dropped):
        raise ValueError("expected {} genes after lifting, found {}".format(EXPECTED_GENES - len(dropped), len(genes)))

    transcripts, tx2gene, internal_stops = [], [], 0
    longest = {}
    for transcript_id in sorted(models, key=_transcript_sort_key):
        model = models[transcript_id]
        if not model["cds"]:
            raise ValueError("transcript without CDS: {}".format(transcript_id))
        seq = genome[model["seqid"]]
        transcripts.append((transcript_id, spliced_sequence(seq, model["intervals"], model["strand"])))
        tx2gene.append((transcript_id, model["gene"]))
        protein = translate_model(seq, model)
        internal_stops += "*" in protein
        current = longest.get(model["gene"])
        if current is None or len(protein) > len(current[1]):
            longest[model["gene"]] = (transcript_id, protein)

    write_fasta(transcripts, reference_dir / "transcripts.fa.gz")
    with (reference_dir / "tx2gene.tsv").open("w", encoding="utf-8") as handle:
        handle.write("transcript_id\tgene_id\n")
        for transcript_id, gene_id in tx2gene:
            handle.write("{}\t{}\n".format(transcript_id, gene_id))
    proteins = [(gene, longest[gene][1]) for gene in sorted(longest, key=_gene_sort_key)]
    write_fasta(proteins, reference_dir / "proteins_longest.fa")
    build_gentrome(reference_dir / "transcripts.fa.gz", genome_path,
                   reference_dir / "gentrome.fa.gz", reference_dir / "decoys.txt")

    manifest = {
        "accession": ACCESSION,
        "species": "Pisaster ochraceus",
        "species_code": "poch",
        "annotation_source": "Dryad doi:{} augustus.hints.gff3 (Ruiz-Ramos et al. 2020)".format(DRYAD_DOI),
        "annotation_sha256": DRYAD_GFF_SHA256,
        "genome_md5": GENOME["md5"],
        "offsets": {names[name][0]: offset for name, offset in OFFSETS.items()},
        "dropped_genes": sorted(ID_PREFIX + gene for gene in dropped),
        "genes": len(genes),
        "transcripts": len(transcripts),
        "transcripts_with_internal_stop": internal_stops,
        "proteins_longest_md5": hashlib.md5((reference_dir / "proteins_longest.fa").read_bytes()).hexdigest(),
    }
    (reference_dir / "reference_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gff", type=Path, required=True, help="augustus.hints.gff3 downloaded from Dryad")
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference") / ACCESSION)
    parser.add_argument("--mirror-dir", type=Path, help="local directory holding the NCBI genome and assembly report")
    args = parser.parse_args()
    manifest = build(args.gff, args.reference_dir, args.mirror_dir)
    print("{genes} genes, {transcripts} transcripts ({transcripts_with_internal_stop} with an internal stop); "
          "dropped {dropped_genes}".format(**manifest))


if __name__ == "__main__":
    main()
