from scripts.prepare_poch_augustus_reference import (
    ID_PREFIX,
    lift_gff,
    read_assembly_report,
    spliced_sequence,
    transcript_models,
    translate_model,
)


REPORT_HEADER = ("# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\t"
                 "GenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n")


def _report(tmp_path, rows):
    path = tmp_path / "report.txt"
    path.write_text(REPORT_HEADER + "".join(
        "{};HRSCAF=1\tassembled-molecule\tI\tChromosome\t{}\t<>\tna\tPrimary Assembly\t{}\tna\n".format(*row)
        for row in rows))
    return read_assembly_report(path)


def _gff(tmp_path, lines):
    path = tmp_path / "augustus.gff3"
    path.write_text("".join("\t".join(fields) + "\n" for fields in lines))
    return path


def _gene(seqid, gene, start, end, strand, cds):
    rows = [[seqid, "AUGUSTUS", "gene", str(start), str(end), ".", strand, ".", "ID=" + gene],
            [seqid, "AUGUSTUS", "mRNA", str(start), str(end), ".", strand, ".",
             "ID={0}.t1;Parent={0};Name={0}.t1".format(gene)]]
    for cds_start, cds_end, phase in cds:
        rows.append([seqid, "AUGUSTUS", "CDS", str(cds_start), str(cds_end), ".", strand, str(phase),
                     "Parent={}.t1".format(gene)])
    return rows


def test_lift_renames_shifts_and_drops_genes_off_the_end(tmp_path):
    names = _report(tmp_path, [("ScA", "CM000001.1", 100), ("ScB", "CM000002.1", 50)])
    gff = _gff(tmp_path, _gene("ScA", "g1", 10, 30, "+", [(10, 30, 0)])
               + _gene("ScB", "g2", 20, 40, "+", [(20, 40, 0)])
               + _gene("ScB", "g3", 45, 58, "+", [(45, 58, 0)]))
    records, dropped = lift_gff(gff, names, offsets={"ScB": -5})
    assert dropped == {"g3"}
    genes = {fields[8]: fields for fields in records if fields[2] == "gene"}
    assert genes["ID=" + ID_PREFIX + "g1"][:5] == ["CM000001.1", "AUGUSTUS", "gene", "10", "30"]
    assert genes["ID=" + ID_PREFIX + "g2"][:5] == ["CM000002.1", "AUGUSTUS", "gene", "15", "35"]
    mrna = next(fields for fields in records if fields[2] == "mRNA" and "g2" in fields[8])
    assert "gene_id={}g2".format(ID_PREFIX) in mrna[8]


def test_minus_strand_two_exon_model_translates_from_its_5prime_phase(tmp_path):
    # Coding sequence ATG AAA TGG TAA (M K W *) on the minus strand, split across two CDS segments
    # with an intron, and preceded by one base of 5' overhang carried as phase 1.
    coding = "C" + "ATGAAATGGTAA"
    minus = coding.translate(str.maketrans("ACGT", "TGCA"))[::-1]  # genomic (+) orientation
    genome = "GG" + minus[:6] + "CCCCC" + minus[6:] + "GG"
    first = (3, 8)            # 3' end of the gene on the minus strand
    second = (14, 20)         # 5' end, holding the overhang base
    names = _report(tmp_path, [("ScA", "CM000001.1", len(genome))])
    gff = _gff(tmp_path, _gene("ScA", "g1", 3, 20, "-", [(*first, 0), (*second, 1)]))
    records, dropped = lift_gff(gff, names, offsets={})
    model = transcript_models(records)[ID_PREFIX + "g1.t1"]
    assert not dropped
    assert spliced_sequence(genome, model["intervals"], "-") == coding
    assert translate_model(genome, model) == "MKW"
