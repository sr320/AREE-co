from aree.raw.augustus import spliced_sequence, translate_model
from scripts.prepare_phel_augustus_reference import ID_PREFIX, read_gtf


def test_gtf_models_are_prefixed_and_translate(tmp_path):
    # ATG AAA | intron | TGG TAA on the plus strand: M K W *.
    genome = "GG" + "ATGAAA" + "CCCCC" + "TGGTAA" + "GG"
    rows = [
        ("gene", 3, 19, ".", "g5"),
        ("transcript", 3, 19, ".", "g5.t1"),
        ("start_codon", 3, 5, "0", 'transcript_id "g5.t1"; gene_id "g5";'),
        ("CDS", 3, 8, "0", 'transcript_id "g5.t1"; gene_id "g5";'),
        ("intron", 9, 13, ".", 'transcript_id "g5.t1"; gene_id "g5";'),
        ("CDS", 14, 16, "0", 'transcript_id "g5.t1"; gene_id "g5";'),
        ("stop_codon", 17, 19, "0", 'transcript_id "g5.t1"; gene_id "g5";'),
    ]
    gtf = tmp_path / "mod_augustus.gtf"
    gtf.write_text("".join("CM000001.1\tAUGUSTUS\t{}\t{}\t{}\t1\t+\t{}\t{}\n".format(*row) for row in rows))
    records, models = read_gtf(gtf)
    model = models[ID_PREFIX + "g5.t1"]
    assert model["gene"] == ID_PREFIX + "g5" and model["seqid"] == "CM000001.1"
    assert spliced_sequence(genome, model["intervals"], "+") == "ATGAAATGGTAA"
    assert translate_model(genome, model) == "MKW"
    assert records[0][8] == 'gene_id "{}g5";'.format(ID_PREFIX)
    assert all(ID_PREFIX + "g5" in fields[8] for fields in records)
