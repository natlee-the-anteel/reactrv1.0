from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from sequence_reference import compare_sequences, mapping_check, main, translation_qc
from species_id_map import IdentifierMap


def test_public_at1g01010_fixture_is_checksum_pinned_and_translates():
    fixture = ROOT / "tests/fixtures/sequence_reference"
    cds = fixture / "public_at1g01010_cds.fasta"
    protein = fixture / "public_at1g01010_protein.fasta"
    mapping = fixture / "public_at1g01010_mapping.tsv"
    assert hashlib.sha256(mapping.read_bytes()).hexdigest() == "064643dd282a74fb9f00fd7eac25a691cffd4b9f9371389b7fe26c339dcfec2a"
    assert hashlib.sha256(cds.read_bytes()).hexdigest() == "a32438dfd2656213605273574dd1cdac6970d4c3601b8a6a477a68e38c865676"
    assert hashlib.sha256(protein.read_bytes()).hexdigest() == "42cb651330f30c794b4f1c5d67c9a4f7c9d2605378cc2afcd72f4ae8b0d91c31"


def test_sequence_comparison_positive_and_negative_controls():
    reference = {"tx1": "ATGGAA"}
    metrics, rows = compare_sequences({"tx1": "ATGGAA"}, reference, "cds", {})
    assert metrics["exact_match_rate"] == 1.0
    assert rows[0]["status"] == "exact_match"
    metrics, rows = compare_sequences({"tx1": "ATGAAA", "extra": "ATG"}, reference, "cds", {})
    assert metrics["categories"] == {"sequence_mismatch": 1, "missing_reference": 1}
    assert metrics["exact_match_rate"] == 0.0


def test_translation_qc_reports_frame_internal_stop_and_partial_completeness():
    rows = translation_qc({"partial": "ATGGAA", "bad": "ATGTAAAAA", "frame": "ATGAA"},
                           {"partial": "ME", "bad": "M*K"}, {"partial"})
    by_id = {row["id"]: row for row in rows}
    assert by_id["partial"]["status"] == "ok"
    assert by_id["partial"]["terminal_completeness_assessable"] is False
    assert by_id["bad"]["internal_stop_codons"] == 1
    assert by_id["bad"]["status"] == "internal_stop"
    assert by_id["frame"]["frame_remainder"] == 2
    assert by_id["frame"]["status"] == "frame_issue"


def test_mapping_reports_unmapped_and_conflicting_ids(tmp_path):
    gff = tmp_path / "test.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tRefSeq\tgene\t1\t90\t.\t+\t.\tID=g1\n"
        "chr1\tRefSeq\tmRNA\t1\t90\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tRefSeq\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=t1;protein_id=p1\n"
    )
    expected = tmp_path / "expected.tsv"
    expected.write_text("protein_id\ttranscript_id\tgene_id\np1\tt-wrong\tg1\np2\tt2\tg2\n")
    metrics, exceptions = mapping_check(gff, expected, None)
    assert metrics["counts"] == {"unmapped": 1, "multiply_mapped": 0, "conflicting": 1}
    assert {row["reason"] for row in exceptions} == {"unmapped", "conflicting"}


def test_mapping_reports_multiply_mapped_protein(tmp_path):
    gff = tmp_path / "multi.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tRefSeq\tgene\t1\t90\t.\t+\t.\tID=g1\n"
        "chr1\tRefSeq\tgene\t100\t190\t.\t+\t.\tID=g2\n"
        "chr1\tRefSeq\tmRNA\t1\t90\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tRefSeq\tmRNA\t100\t190\t.\t+\t.\tID=t2;Parent=g2\n"
        "chr1\tRefSeq\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=t1;protein_id=p1\n"
        "chr1\tRefSeq\tCDS\t100\t190\t.\t+\t0\tID=c2;Parent=t2;protein_id=p1\n"
    )
    expected = tmp_path / "expected.tsv"
    expected.write_text("protein_id\ttranscript_id\tgene_id\np1\tt1\tg1\n")
    metrics, exceptions = mapping_check(gff, expected, None)
    assert metrics["counts"]["multiply_mapped"] == 1
    assert exceptions[0]["reason"] == "multiply_mapped"


def test_reversible_identifier_map_round_trip(tmp_path):
    mapping = IdentifierMap()
    mapping.add("arabidopsis", "gene", "AT1G01010")
    path = tmp_path / "ids.tsv"
    mapping.write(path)
    metrics, exceptions = mapping_check(None, None, path)
    assert metrics["exception_count"] == 0
    assert exceptions == []
    assert IdentifierMap.read(path).restore(next(iter(mapping._reverse))) == (
        "arabidopsis", "gene", "AT1G01010"
    )


def test_cli_checks_public_reference_and_writes_reports(tmp_path):
    fixture = ROOT / "tests/fixtures/sequence_reference"
    cds = fixture / "public_at1g01010_cds.fasta"
    tx = fixture / "public_at1g01010_transcript.fasta"
    protein = fixture / "public_at1g01010_protein.fasta"
    output = tmp_path / "report.json"
    rc = main([
        "--predicted-cds", str(cds), "--reference-cds", str(cds),
        "--reference-cds-sha256", hashlib.sha256(cds.read_bytes()).hexdigest(),
        "--predicted-transcripts", str(tx), "--reference-transcripts", str(tx),
        "--reference-transcripts-sha256", hashlib.sha256(tx.read_bytes()).hexdigest(),
        "--predicted-proteins", str(protein), "--reference-proteins", str(protein),
        "--reference-proteins-sha256", hashlib.sha256(protein.read_bytes()).hexdigest(),
        "--partial-model-ids", "AT1G01010.1", "--output", str(output),
    ])
    assert rc == 0
    report = json.loads(output.read_text())
    assert report["sequence_comparisons"]["cds"]["exact_match_rate"] == 1.0
    assert report["sequence_comparisons"]["transcript"]["exact_match_rate"] == 1.0
    assert report["translation_qc"][0]["terminal_completeness_assessable"] is False
    assert output.with_suffix(".exceptions.tsv").is_file()


def test_cli_rejects_reference_checksum_mismatch(tmp_path):
    fixture = ROOT / "tests/fixtures/sequence_reference/public_at1g01010_cds.fasta"
    assert main(["--predicted-cds", str(fixture), "--reference-cds", str(fixture),
                 "--reference-cds-sha256", "0" * 64, "--output", str(tmp_path / "bad.json")]) == 2
