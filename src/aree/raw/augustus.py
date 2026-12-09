"""Shared steps for building a Salmon reference from AUGUSTUS gene models on a GenBank assembly.

AUGUSTUS models have no UTRs, so each transcript is its spliced CDS (start and stop codons
included). A species script parses its own annotation file into transcript models
({transcript_id: {"gene", "seqid", "strand", "intervals", "cds"}}, where intervals are the coding
features and cds holds (start, end, phase) triples) and passes them to write_reference_outputs.
"""

import csv
import gzip
import hashlib
from pathlib import Path

from aree.raw.reference import build_gentrome


CODING_FEATURES = {"CDS", "start_codon", "stop_codon"}

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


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


def write_reference_outputs(models, genome_path, reference_dir, gene_sort_key, transcript_sort_key):
    """Write transcripts.fa.gz, tx2gene.tsv, proteins_longest.fa and the Salmon gentrome with decoys.

    Returns a summary dict (genes, transcripts, transcripts_with_internal_stop, proteins_longest_md5).
    """
    genome = read_genome(genome_path)
    transcripts, tx2gene, internal_stops, longest = [], [], 0, {}
    for transcript_id in sorted(models, key=transcript_sort_key):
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

    reference_dir = Path(reference_dir)
    write_fasta(transcripts, reference_dir / "transcripts.fa.gz")
    with (reference_dir / "tx2gene.tsv").open("w", encoding="utf-8") as handle:
        handle.write("transcript_id\tgene_id\n")
        for transcript_id, gene_id in tx2gene:
            handle.write("{}\t{}\n".format(transcript_id, gene_id))
    proteins = [(gene, longest[gene][1]) for gene in sorted(longest, key=gene_sort_key)]
    write_fasta(proteins, reference_dir / "proteins_longest.fa")
    build_gentrome(reference_dir / "transcripts.fa.gz", genome_path,
                   reference_dir / "gentrome.fa.gz", reference_dir / "decoys.txt")
    return {
        "genes": len(longest),
        "transcripts": len(transcripts),
        "transcripts_with_internal_stop": internal_stops,
        "proteins_longest_md5": hashlib.md5((reference_dir / "proteins_longest.fa").read_bytes()).hexdigest(),
    }


def augustus_annotations(tx2gene_path, reference_release):
    """One annotation row per AUGUSTUS gene in tx2gene, keyed by its prefixed gene ID."""
    with Path(tx2gene_path).open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        genes = {row[1] for row in reader if row and row[1] != "gene_id"}
    return {
        gene: {
            "feature_id_standardized": gene,
            "gene_symbol": gene.rsplit("_", 1)[-1],
            "description": "AUGUSTUS gene model (no functional annotation)",
            "gene_biotype": "protein_coding",
            "annotation_release": reference_release,
        }
        for gene in genes
    }
