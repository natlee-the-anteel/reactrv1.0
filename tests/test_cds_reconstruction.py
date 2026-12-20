"""Regression tests for transcript-oriented, phase-aware GFF3 CDS assembly."""

from pathlib import Path

import pytest
from Bio.Seq import Seq

from scripts.cds_reconstruction import (
    CDSReconstructionError,
    reconstruct_cds_sequences,
    reverse_complement,
    write_cds_fasta,
)


def put_sequence(genome: list[str], start: int, sequence: str) -> None:
    """Place a sequence at a 1-based coordinate in a mutable test genome."""
    genome[start - 1 : start - 1 + len(sequence)] = list(sequence)


def write_gff(path: Path, rows: list[str]) -> Path:
    path.write_text(
        "##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8"
    )
    return path


def get_single_record(genome: str, gff: Path):
    records = reconstruct_cds_sequences({"chr1": genome}, gff)
    assert len(records) == 1
    return records[0]


def test_positive_strand_multiexon_cds_is_in_transcript_order_and_translates(
    tmp_path: Path,
):
    genome = ["N"] * 20
    put_sequence(genome, 1, "ATGG")
    put_sequence(genome, 10, "CTTAA")
    gff = write_gff(
        tmp_path / "positive.gff3",
        [
            "chr1\ttest\tCDS\t1\t4\t.\t+\t0\tParent=tx_plus;protein_id=XP_PLUS",
            "chr1\ttest\tCDS\t10\t14\t.\t+\t2\tParent=tx_plus;protein_id=XP_PLUS",
        ],
    )

    record = get_single_record("".join(genome), gff)

    assert record.id == "XP_PLUS"
    assert record.sequence == "ATGGCTTAA"
    assert str(Seq(record.sequence).translate(to_stop=True)) == "MA"
    assert record.source_transcripts == ("tx_plus",)


def test_negative_strand_multiexon_cds_reverses_fragment_order_and_translates(
    tmp_path: Path,
):
    genome = ["N"] * 30
    put_sequence(genome, 20, reverse_complement("ATGG"))
    put_sequence(genome, 5, reverse_complement("CTTAA"))
    gff = write_gff(
        tmp_path / "negative.gff3",
        [
            "chr1\ttest\tCDS\t5\t9\t.\t-\t2\tParent=tx_minus;protein_id=XP_MINUS",
            "chr1\ttest\tCDS\t20\t23\t.\t-\t0\tParent=tx_minus;protein_id=XP_MINUS",
        ],
    )

    record = get_single_record("".join(genome), gff)

    assert record.sequence == "ATGGCTTAA"
    assert str(Seq(record.sequence).translate(to_stop=True)) == "MA"
    assert record.source_transcripts == ("tx_minus",)


def test_first_phase_trims_only_leading_partial_codon_and_checks_next_phase(
    tmp_path: Path,
):
    genome = ["N"] * 20
    put_sequence(genome, 1, "AATG")
    put_sequence(genome, 10, "GCTTAA")
    gff = write_gff(
        tmp_path / "partial.gff3",
        [
            "chr1\ttest\tCDS\t1\t4\t.\t+\t1\tParent=tx_partial;protein_id=XP_PARTIAL",
            "chr1\ttest\tCDS\t10\t15\t.\t+\t0\tParent=tx_partial;protein_id=XP_PARTIAL",
        ],
    )

    record = get_single_record("".join(genome), gff)

    assert record.first_phase == 1
    assert record.sequence == "ATGGCTTAA"
    assert str(Seq(record.sequence).translate(to_stop=True)) == "MA"


def test_inconsistent_internal_phase_is_rejected(tmp_path: Path):
    genome = ["N"] * 20
    put_sequence(genome, 1, "ATGG")
    put_sequence(genome, 10, "CTTAA")
    gff = write_gff(
        tmp_path / "bad_phase.gff3",
        [
            "chr1\ttest\tCDS\t1\t4\t.\t+\t0\tParent=tx_bad;protein_id=XP_BAD",
            "chr1\ttest\tCDS\t10\t14\t.\t+\t1\tParent=tx_bad;protein_id=XP_BAD",
        ],
    )

    with pytest.raises(CDSReconstructionError, match="observed 1, expected 2"):
        reconstruct_cds_sequences({"chr1": "".join(genome)}, gff)


def test_multiple_proteins_and_transcript_parents_are_kept_separate(tmp_path: Path):
    genome = ["N"] * 12
    put_sequence(genome, 1, "ATG")
    put_sequence(genome, 7, "GCT")
    gff = write_gff(
        tmp_path / "multiple_ids.gff3",
        [
            "chr1\ttest\tCDS\t1\t3\t.\t+\t0\tParent=tx_a;protein_id=XP_A,XP_A_ALT",
            "chr1\ttest\tCDS\t7\t9\t.\t+\t0\tParent=tx_b;protein_id=XP_B",
            "chr1\ttest\tCDS\t10\t12\t.\t+\t0\tParent=tx_shared_a,tx_shared_b",
        ],
    )

    records = reconstruct_cds_sequences({"chr1": "".join(genome)}, gff)
    by_id = {record.id: record for record in records}

    assert set(by_id) == {"XP_A", "XP_A_ALT", "XP_B", "tx_shared_a", "tx_shared_b"}
    assert by_id["XP_A"].source_transcripts == ("tx_a",)
    assert by_id["XP_A_ALT"].source_transcripts == ("tx_a",)
    assert by_id["XP_B"].source_transcripts == ("tx_b",)
    assert by_id["tx_shared_a"].sequence == "NNN"
    assert by_id["tx_shared_b"].sequence == "NNN"


def test_missing_genome_sequence_id_fails_instead_of_silently_skipping(
    tmp_path: Path,
):
    gff = write_gff(
        tmp_path / "missing_seqid.gff3",
        [
            "missing_contig\ttest\tCDS\t1\t3\t.\t+\t0\tParent=tx1;protein_id=XP1"
        ],
    )

    with pytest.raises(CDSReconstructionError, match="absent from genome FASTA"):
        reconstruct_cds_sequences({"chr1": "ATG"}, gff)


def test_fasta_writer_uses_identifier_and_wraps_sequence(tmp_path: Path):
    genome = ["N"] * 9
    put_sequence(genome, 1, "ATGGCTTAA")
    gff = write_gff(
        tmp_path / "single.gff3",
        ["chr1\ttest\tCDS\t1\t9\t.\t+\t0\tParent=tx1;protein_id=XP1"],
    )
    records = reconstruct_cds_sequences({"chr1": "".join(genome)}, gff)
    output = tmp_path / "cds.fasta"

    write_cds_fasta(records, output, width=4)

    assert output.read_text(encoding="utf-8") == ">XP1\nATGG\nCTTA\nA\n"
