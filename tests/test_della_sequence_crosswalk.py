from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import pytest
from openpyxl import Workbook

MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "della_sequence_crosswalk.py"
SPEC = importlib.util.spec_from_file_location("della_sequence_crosswalk", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)
PUBLISHED = MODULE.PUBLISHED


def _write_workbook(path: Path, sequences: dict[str, str]) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Table S1"
    sheet.append(["Table S1 Protein sequences", "Sequence", ""])
    for name, sequence in sequences.items():
        sheet.append([name, sequence, ""])
    workbook.save(path)
    workbook.close()


def _write_inputs(tmp_path: Path, *, mutate_first: bool = False, ambiguous_first: bool = False):
    sequences = {
        "VdDELLA1": "M" * PUBLISHED["VdDELLA1"]["table_s1_aa"],
        "VdDELLA2": "A" * PUBLISHED["VdDELLA2"]["table_s1_aa"],
        "VdDELLA3": "G" * PUBLISHED["VdDELLA3"]["table_s1_aa"],
    }
    workbook = tmp_path / "supplement.xlsx"
    _write_workbook(workbook, sequences)

    target_sequences = dict(sequences)
    if mutate_first:
        target_sequences["VdDELLA1"] = "A" + target_sequences["VdDELLA1"][1:]

    protein_ids = {
        "VdDELLA1": "XP_001.1",
        "VdDELLA2": "XP_002.1",
        "VdDELLA3": "XP_003.1",
    }
    proteome = tmp_path / "proteins.faa"
    with proteome.open("w", encoding="utf-8") as handle:
        for name, sequence in target_sequences.items():
            handle.write(f">{protein_ids[name]}\n{sequence}\n")

    gff_rows = ["##gff-version 3"]
    parents = {
        "VdDELLA1": ["tx1", "tx1_alt"] if ambiguous_first else ["tx1"],
        "VdDELLA2": ["tx2"],
        "VdDELLA3": ["tx3"],
    }
    genes = {
        "VdDELLA1": ["gene1", "gene1_alt"] if ambiguous_first else ["gene1"],
        "VdDELLA2": ["gene2"],
        "VdDELLA3": ["gene3"],
    }
    locus_tags = {
        "gene1": "Vadar_1",
        "gene1_alt": "Vadar_1_alt",
        "gene2": "Vadar_2",
        "gene3": "Vadar_3",
    }
    counter = 1
    for name in ("VdDELLA1", "VdDELLA2", "VdDELLA3"):
        protein_id = protein_ids[name]
        for transcript_id, gene_id in zip(parents[name], genes[name]):
            start = counter * 100
            end = start + 20
            counter += 1
            gff_rows.append(
                f"chr1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID={gene_id};locus_tag={locus_tags[gene_id]}"
            )
            published_id = PUBLISHED[name]["locus"]
            gff_rows.append(
                f"chr1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID={transcript_id};Parent={gene_id};orig_transcript_id={published_id}"
            )
            gff_rows.append(
                f"chr1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID=cds_{transcript_id};Parent={transcript_id};protein_id={protein_id}"
            )
    gff3 = tmp_path / "annotation.gff3"
    gff3.write_text("\n".join(gff_rows) + "\n", encoding="utf-8")
    return workbook, proteome, gff3, sequences


def _run(workbook, proteome, gff3, output_dir):
    return MODULE.build_crosswalk(
        workbook,
        proteome,
        gff3,
        output_dir,
        target_assembly="GCA_020921065.1",
        target_taxid=229202,
        annotation_provider="Hulse-KempLab",
        annotation_release="2021-11-22",
        expected_workbook_md5=MODULE.digest_file(workbook, "md5"),
    )


def test_exact_sequence_and_unique_gene_crosswalk_emits_hashes_only(tmp_path):
    workbook, proteome, gff3, sequences = _write_inputs(tmp_path)
    output = tmp_path / "crosswalk"
    summary = _run(workbook, proteome, gff3, output)

    assert summary["overall_status"] == "PASS"
    assert [item["sequence_match_status"] for item in summary["query_results"]] == [
        "EXACT_UNIQUE", "EXACT_UNIQUE", "EXACT_UNIQUE"
    ]
    assert [item["locus_mapping_status"] for item in summary["query_results"]] == [
        "MAPPED_UNIQUE_GENE", "MAPPED_UNIQUE_GENE", "MAPPED_UNIQUE_GENE"
    ]
    assert all(item["published_transcript_id_match"] for item in summary["query_results"])
    tsv = (output / "published_della_to_ncbi_target_crosswalk.tsv").read_text()
    summary_json = (output / "published_della_to_ncbi_target_crosswalk_summary.json").read_text()
    for sequence in sequences.values():
        assert sequence not in tsv
        assert sequence not in summary_json
    assert "XP_001.1" in tsv
    assert "gene1" in tsv
    assert "Vadar_1" in tsv
    assert (output / "crosswalk_status.md").is_file()


def test_no_exact_sequence_is_review_not_a_false_locus_match(tmp_path):
    workbook, proteome, gff3, _ = _write_inputs(tmp_path, mutate_first=True)
    summary = _run(workbook, proteome, gff3, tmp_path / "crosswalk")
    first = summary["query_results"][0]
    assert first["sequence_match_status"] == "NO_EXACT_MATCH"
    assert first["locus_mapping_status"] == "NOT_ASSESSED_NO_EXACT_MATCH"
    assert summary["overall_status"] == "REVIEW"


def test_multiple_gene_parents_are_not_called_a_unique_locus(tmp_path):
    workbook, proteome, gff3, _ = _write_inputs(tmp_path, ambiguous_first=True)
    summary = _run(workbook, proteome, gff3, tmp_path / "crosswalk")
    first = summary["query_results"][0]
    assert first["sequence_match_status"] == "EXACT_UNIQUE"
    assert first["locus_mapping_status"] == "AMBIGUOUS_OR_INCOMPLETE_GFF3_MAPPING"
    assert summary["overall_status"] == "REVIEW"


def test_workbook_md5_mismatch_is_rejected(tmp_path):
    workbook, proteome, gff3, _ = _write_inputs(tmp_path)
    with pytest.raises(ValueError, match="workbook MD5 mismatch"):
        MODULE.build_crosswalk(
            workbook,
            proteome,
            gff3,
            tmp_path / "crosswalk",
            target_assembly="GCA_020921065.1",
            target_taxid=229202,
            annotation_provider="Hulse-KempLab",
            annotation_release="2021-11-22",
            expected_workbook_md5="0" * 32,
        )
