from __future__ import annotations

import pytest
from Bio.Seq import Seq

from scripts.cds_reconstruction import (
    read_fasta,
    reconstruct_cds_records,
    reverse_complement,
    write_fasta,
)


def write_gff(path, rows):
    path.write_text("##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8")


def cds(seqid, start, end, strand, phase, attrs):
    return "\t".join(
        [seqid, "test", "CDS", str(start), str(end), ".", strand, str(phase), attrs]
    )


def test_plus_strand_multi_exon_order_and_phase(tmp_path):
    genome = {"chr1": "ATGA" + "NNNN" + "CCTAA"}
    gff = tmp_path / "plus.gff3"
    write_gff(gff, [
        cds("chr1", 1, 4, "+", 0, "ID=cds-p;Parent=rna-p;protein_id=prot-p"),
        cds("chr1", 9, 13, "+", 2, "ID=cds-p;Parent=rna-p;protein_id=prot-p"),
    ])
    record = reconstruct_cds_records(genome, gff)[0]
    assert record.sequence == "ATGACCTAA"
    assert str(Seq(record.sequence).translate()) == "MT*"
    assert record.phase_warnings == ()


def test_minus_strand_multi_exon_order_and_reverse_complement(tmp_path):
    genome = {"chr1": "AAANNNCCCGGG"}
    gff = tmp_path / "minus.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, "-", 0, "Parent=rna-m;protein_id=prot-m"),
        cds("chr1", 10, 12, "-", 0, "Parent=rna-m;protein_id=prot-m"),
    ])
    record = reconstruct_cds_records(genome, gff)[0]
    assert record.sequence == "CCCTTT"
    assert str(Seq(record.sequence).translate()) == "PF"


def test_initial_phase_trims_only_leading_partial_codon(tmp_path):
    genome = {"chr1": "AATG" + "NNNNN" + "CCC"}
    gff = tmp_path / "initial-phase.gff3"
    write_gff(gff, [
        cds("chr1", 1, 4, "+", 1, "Parent=rna;protein_id=prot"),
        cds("chr1", 10, 12, "+", 0, "Parent=rna;protein_id=prot"),
    ])
    record = reconstruct_cds_records(genome, gff)[0]
    assert record.sequence == "ATGCCC"
    assert str(Seq(record.sequence).translate()) == "MP"
    assert record.initial_phase == 1


def test_internal_phase_keeps_split_codon_bases(tmp_path):
    genome = {"chr1": "ATGA" + "NNNNN" + "CCTAA"}
    gff = tmp_path / "split-codon.gff3"
    write_gff(gff, [
        cds("chr1", 1, 4, "+", 0, "Parent=rna;protein_id=prot"),
        cds("chr1", 10, 14, "+", 2, "Parent=rna;protein_id=prot"),
    ])
    record = reconstruct_cds_records(genome, gff)[0]
    assert record.sequence == "ATGACCTAA"


def test_multiple_proteins_and_multi_parent_fallback(tmp_path):
    genome = {"chr1": "ATGAAATTT"}
    gff = tmp_path / "ids.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, "+", 0, "Parent=rna1;protein_id=prot1"),
        cds("chr1", 4, 6, "+", 0, "Parent=rna2;protein_id=prot2"),
        cds("chr1", 7, 9, "+", 0, "Parent=rna3,rna4"),
    ])
    records = {r.identifier: r.sequence for r in reconstruct_cds_records(genome, gff)}
    assert records == {"prot1": "ATG", "prot2": "AAA", "rna3": "TTT", "rna4": "TTT"}


def test_missing_genome_seqid_is_explicit_error(tmp_path):
    gff = tmp_path / "missing-seqid.gff3"
    write_gff(gff, [cds("missing", 1, 3, "+", 0, "Parent=rna;protein_id=prot")])
    with pytest.raises(ValueError, match="absent from FASTA"):
        reconstruct_cds_records({"chr1": "ATG"}, gff)


def test_phase_disagreement_warns_but_retains_annotated_bases(tmp_path):
    genome = {"chr1": "ATGAAACCC"}
    gff = tmp_path / "bad-phase.gff3"
    write_gff(gff, [
        cds("chr1", 1, 4, "+", 0, "Parent=rna;protein_id=prot"),
        cds("chr1", 7, 9, "+", 0, "Parent=rna;protein_id=prot"),
    ])
    with pytest.warns(RuntimeWarning, match="phase 0 disagrees with expected phase 2"):
        record = reconstruct_cds_records(genome, gff)[0]
    assert record.sequence == "ATGACCC"
    assert len(record.phase_warnings) == 1


def test_invalid_phase_is_rejected(tmp_path):
    gff = tmp_path / "invalid-phase.gff3"
    write_gff(gff, [cds("chr1", 1, 3, "+", ".", "Parent=rna;protein_id=prot")])
    with pytest.raises(ValueError, match="phase must be 0, 1, or 2"):
        reconstruct_cds_records({"chr1": "ATG"}, gff)


def test_multiseqid_cds_fails_instead_of_inventing_trans_splice_order(tmp_path):
    gff = tmp_path / "multi-seqid.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, "+", 0, "Parent=rna;protein_id=prot"),
        cds("chr2", 1, 3, "+", 0, "Parent=rna;protein_id=prot"),
    ])
    with pytest.raises(ValueError, match="spans multiple genomic seqids"):
        reconstruct_cds_records({"chr1": "ATG", "chr2": "CCC"}, gff)


def test_reverse_complement_supports_iupac_bases():
    assert reverse_complement("ACGTRYSWKMBDHVN") == "NBDHVKMWSRYACGT"


def test_fasta_writer_preserves_id_and_phase_metadata(tmp_path):
    gff = tmp_path / "writer.gff3"
    write_gff(gff, [cds("chr1", 1, 3, "+", 0, "Parent=rna;protein_id=prot")])
    record = reconstruct_cds_records({"chr1": "ATG"}, gff)[0]
    output = tmp_path / "out" / "cds.fasta"
    write_fasta([record], output)
    assert read_fasta(output) == {"prot": "ATG"}
    assert "initial_phase=0" in output.read_text()

 
@pytest.mark.parametrize("unknown_strand", [".", "?"])
def test_unknown_gff3_strand_is_strict_by_default_and_audited_when_requested(
    tmp_path, unknown_strand
):
    gff = tmp_path / f"unknown-strand-{unknown_strand}.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, unknown_strand, 0, "Parent=rna-bad;protein_id=bad"),
        cds("chr1", 4, 6, "+", 0, "Parent=rna-good;protein_id=good"),
    ])
    genome = {"chr1": "ATGAAATTT"}
    with pytest.raises(ValueError, match="unsupported strand values"):
        reconstruct_cds_records(genome, gff)

    conflicts = []
    records = reconstruct_cds_records(genome, gff, strand_conflicts=conflicts)
    assert [(record.identifier, record.sequence) for record in records] == [
        ("good", "AAA")
    ]
    assert len(conflicts) == 1
    assert conflicts[0]["identifier"] == "bad"
    assert conflicts[0]["reason"] == "unsupported strand values; orientation cannot be inferred"
    assert conflicts[0]["strands"] == [unknown_strand]
    assert conflicts[0]["unsupported_strands"] == [unknown_strand]
    assert conflicts[0]["features"][0]["line_number"] == 2


def test_trans_spliced_rps12_style_mixed_unknown_strand_is_quarantined(tmp_path):
    # NCBI TAIR10.1 has BAA84409.1 with one '-' and two '?' parts, while the
    # alternative BAA84432.1 record at the same gene has three consistently '-' parts.
    # Exclude only the unorientable protein; preserve the reconstructable alternative.
    gff = tmp_path / "trans-spliced-rps12.gff3"
    write_gff(gff, [
        cds("chrC", 10, 12, "-", 0, "Parent=gene-rps12;protein_id=BAA84409.1"),
        cds("chrC", 30, 32, "?", 0, "Parent=gene-rps12;protein_id=BAA84409.1"),
        cds("chrC", 40, 42, "?", 0, "Parent=gene-rps12;protein_id=BAA84409.1"),
        cds("chrC", 10, 12, "-", 0, "Parent=gene-rps12;protein_id=BAA84432.1"),
        cds("chrC", 30, 32, "-", 0, "Parent=gene-rps12;protein_id=BAA84432.1"),
        cds("chrC", 40, 42, "-", 0, "Parent=gene-rps12;protein_id=BAA84432.1"),
    ])
    conflicts = []
    records = reconstruct_cds_records(
        {"chrC": "A" * 50}, gff, strand_conflicts=conflicts
    )
    assert [(record.identifier, record.sequence) for record in records] == [
        ("BAA84432.1", "TTTTTTTTT")
    ]
    assert len(conflicts) == 1
    assert conflicts[0]["identifier"] == "BAA84409.1"
    assert conflicts[0]["strands"] == ["-", "?"]
    assert conflicts[0]["unsupported_strands"] == ["?"]
    assert [feature["line_number"] for feature in conflicts[0]["features"]] == [2, 3, 4]


def test_mixed_strand_is_strict_by_default_and_quarantined_when_requested(tmp_path):
    gff = tmp_path / "mixed.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, "+", 0, "Parent=rna;protein_id=bad"),
        cds("chr1", 4, 6, "-", 0, "Parent=rna;protein_id=bad"),
        cds("chr1", 7, 9, "+", 0, "Parent=other;protein_id=good"),
    ])
    genome = {"chr1": "ATGAAATTT"}
    with pytest.raises(ValueError, match="inconsistent strand"):
        reconstruct_cds_records(genome, gff)
    conflicts = []
    records = reconstruct_cds_records(genome, gff, strand_conflicts=conflicts)
    assert [(r.identifier, r.sequence) for r in records] == [("good", "TTT")]
    assert len(conflicts) == 1
    assert conflicts[0]["identifier"] == "bad"
    assert conflicts[0]["strands"] == ["+", "-"]
    assert len(conflicts[0]["features"]) == 2


def test_out_of_bounds_is_strict_by_default_and_audited_when_requested(tmp_path):
    gff = tmp_path / "bounds.gff3"
    write_gff(gff, [
        cds("chr1", 1, 3, "+", 0, "Parent=rna;protein_id=bad"),
        cds("chr1", 8, 12, "+", 0, "Parent=rna;protein_id=bad"),
        cds("chr1", 4, 6, "+", 0, "Parent=other;protein_id=good"),
    ])
    genome = {"chr1": "ATGAAATTT"}
    with pytest.raises(ValueError, match="exceeds"):
        reconstruct_cds_records(genome, gff)
    conflicts = []
    records = reconstruct_cds_records(genome, gff, coordinate_conflicts=conflicts)
    assert [(r.identifier, r.sequence) for r in records] == [("good", "AAA")]
    assert len(conflicts) == 1
    assert conflicts[0]["identifier"] == "bad"
    assert conflicts[0]["reference_length"] == 9
    assert len(conflicts[0]["features"]) == 2
