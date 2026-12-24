import csv
import json
from pathlib import Path

import pytest

from study.scripts.build_ncbi_crosswalk import build_crosswalk


def write(path: Path, content: str) -> Path:
    path.write_text(content, encoding="utf-8")
    return path


def reference_fixture(tmp_path: Path, prediction_fasta: str = ">NP_0001.1\nATGGCTTAA\n"):
    predicted = write(tmp_path / "predicted.fasta", prediction_fasta)
    cds = write(
        tmp_path / "cds.fna",
        ">lcl|NC_000001.1_cds_NP_0001.1_1 [protein_id=NP_0001.1] [gbkey=CDS]\nATGGCTTAA\n",
    )
    proteins = write(tmp_path / "protein.faa", ">NP_0001.1 example protein\nMA*\n")
    rna = write(tmp_path / "rna.fna", ">XM_0001.1 example transcript\nATGGCTTAA\n")
    gff = write(
        tmp_path / "reference.gff3",
        "##gff-version 3\n"
        "chr1\tNCBI\tgene\t1\t9\t.\t+\t.\tID=gene-LOC1\n"
        "chr1\tNCBI\tmRNA\t1\t9\t.\t+\t.\tID=rna-XM_0001.1;Parent=gene-LOC1;transcript_id=XM_0001.1\n"
        "chr1\tNCBI\tCDS\t1\t9\t.\t+\t0\tID=cds-NP_0001.1;Parent=rna-XM_0001.1;protein_id=NP_0001.1;transcript_id=XM_0001.1\n",
    )
    return predicted, cds, proteins, rna, gff


def test_builds_crosswalk_from_exact_protein_transcript_and_parent_ids(tmp_path):
    inputs = reference_fixture(tmp_path)
    output = tmp_path / "out"
    summary = build_crosswalk("rice", *inputs, output)

    assert summary["prediction_records_with_unique_cds_crosswalk"] == 1
    with (output / "rice_aliases.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows == [{
        "prediction_id": "NP_0001.1",
        "reference_cds_id": "lcl|NC_000001.1_cds_NP_0001.1_1",
        "reference_protein_id": "NP_0001.1",
        "reference_rna_id": "XM_0001.1",
        "reference_gene_id": "gene-LOC1",
        "reference_gff_transcript_id": "rna-XM_0001.1",
    }]
    assert summary["exception_count"] == 0


def test_no_gene_symbol_or_description_matching(tmp_path):
    inputs = reference_fixture(tmp_path, prediction_fasta=">LOC1 hypothetical protein\nATGGCTTAA\n")
    output = tmp_path / "out"
    summary = build_crosswalk("rice", *inputs, output)
    assert summary["prediction_records_with_unique_cds_crosswalk"] == 0
    with (output / "rice_aliases.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["reference_cds_id"] == ""
    with (output / "rice_crosswalk_exceptions.tsv").open(newline="") as handle:
        exceptions = list(csv.DictReader(handle, delimiter="\t"))
    assert any(row["category"] == "prediction_without_exact_ncbi_protein_id"
               for row in exceptions)


def test_ambiguous_reference_cds_accession_is_not_resolved(tmp_path):
    inputs = list(reference_fixture(tmp_path))
    inputs[1] = write(
        tmp_path / "cds.fna",
        ">lcl|NC_1_cds_1 [protein_id=NP_0001.1]\nATGGCTTAA\n"
        ">lcl|NC_1_cds_2 [protein_id=NP_0001.1]\nATGGCTTAA\n",
    )
    output = tmp_path / "out"
    summary = build_crosswalk("rice", *inputs, output)
    assert summary["prediction_records_with_unique_cds_crosswalk"] == 0
    with (output / "rice_aliases.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["reference_cds_id"] == ""
    with (output / "rice_crosswalk_exceptions.tsv").open(newline="") as handle:
        exceptions = list(csv.DictReader(handle, delimiter="\t"))
    assert any(row["category"] == "ambiguous_reference_cds_mapping"
               for row in exceptions)


def test_missing_exact_rna_mapping_is_reported_but_cds_match_is_retained(tmp_path):
    inputs = list(reference_fixture(tmp_path))
    inputs[3] = write(tmp_path / "rna.fna", ">XM_9999.1 unrelated transcript\nATGGCTTAA\n")
    output = tmp_path / "out"
    summary = build_crosswalk("rice", *inputs, output)
    assert summary["prediction_records_with_unique_cds_crosswalk"] == 1
    with (output / "rice_aliases.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["reference_cds_id"]
    assert rows[0]["reference_gff_transcript_id"] == "rna-XM_0001.1"
    assert rows[0]["reference_rna_id"] == ""
    with (output / "rice_crosswalk_exceptions.tsv").open(newline="") as handle:
        exceptions = list(csv.DictReader(handle, delimiter="\t"))
    assert any(row["category"] == "reference_rna_fasta_unresolved" for row in exceptions)


def test_summary_contains_input_hashes(tmp_path):
    inputs = reference_fixture(tmp_path)
    output = tmp_path / "out"
    build_crosswalk("arabidopsis", *inputs, output)
    summary = json.loads((output / "arabidopsis_crosswalk_summary.json").read_text())
    assert summary["inputs"]
    assert all(len(item["sha256"]) == 64 for item in summary["inputs"].values())



def test_gff3_index_retains_only_gene_transcript_and_cds_rows(tmp_path):
    from study.scripts.build_ncbi_crosswalk import load_gff3

    gff = write(
        tmp_path / "large-style.gff3",
        "chr1\tNCBI\tregion\t1\t1000\t.\t+\t.\tID=region1\n"
        "chr1\tNCBI\tgene\t1\t100\t.\t+\t.\tID=gene1\n"
        "chr1\tNCBI\tmRNA\t1\t100\t.\t+\t.\tID=tx1;Parent=gene1;transcript_id=XM_1.1\n"
        "chr1\tNCBI\texon\t1\t30\t.\t+\t.\tID=exon1;Parent=tx1\n"
        "chr1\tNCBI\tCDS\t1\t30\t.\t+\t0\tID=cds1;Parent=tx1;protein_id=NP_1.1\n"
    )
    features, parents, cds, transcripts = load_gff3(gff)
    assert set(features) == {"gene1", "tx1"}
    assert set(parents) == {"tx1"}
    assert set(cds) == {"NP_1.1"}
    assert transcripts == {"XM_1.1": ["tx1"]}

def test_preserves_ncbi_trans_splicing_interval_as_explicit_exception(tmp_path):
    inputs = list(reference_fixture(tmp_path))
    gff = inputs[4]
    original = gff.read_text(encoding="utf-8")
    normal = (
        "chr1\\tNCBI\\tmRNA\\t1\\t9\\t.\\t+\\t.\\t"
        "ID=rna-XM_0001.1;Parent=gene-LOC1;transcript_id=XM_0001.1"
    )
    trans_spliced = (
        "chr1\\tNCBI\\tmRNA\\t9\\t1\\t.\\t?\\t.\\t"
        "ID=rna-XM_0001.1;Parent=gene-LOC1;transcript_id=XM_0001.1;"
        "exception=RNA%20editing%2C%20trans-splicing"
    )
    assert normal in original
    gff.write_text(original.replace(normal, trans_spliced), encoding="utf-8")

    output = tmp_path / "out"
    summary = build_crosswalk("arabidopsis", *inputs, output)

    assert summary["prediction_records_with_unique_cds_crosswalk"] == 1
    assert summary["noncanonical_gff3_trans_splicing_intervals"] == 1
    with (output / "arabidopsis_aliases.tsv").open(newline="") as handle:
        aliases = list(csv.DictReader(handle, delimiter="\\t"))
    assert aliases[0]["reference_cds_id"]
    assert aliases[0]["reference_gff_transcript_id"] == "rna-XM_0001.1"
    with (output / "arabidopsis_crosswalk_exceptions.tsv").open(newline="") as handle:
        exceptions = list(csv.DictReader(handle, delimiter="\\t"))
    rows = [row for row in exceptions
            if row["category"] == "noncanonical_gff3_trans_splicing_interval"]
    assert len(rows) == 1
    assert "450745" not in rows[0]["detail"]  # the fixture's own exact 9..1 interval is retained
    assert "9..1" in rows[0]["detail"]
    assert "RNA editing, trans-splicing" in rows[0]["detail"]


def test_rejects_descending_gff3_interval_without_trans_splicing_exception(tmp_path):
    from study.scripts.build_ncbi_crosswalk import load_gff3

    gff = write(
        tmp_path / "invalid.gff3",
        "chr1\\tNCBI\\tmRNA\\t9\\t1\\t.\\t?\\t.\\t"
        "ID=tx1;Parent=gene1;transcript_id=XM_1.1\\n",
    )
    with pytest.raises(ValueError, match="invalid 1-based inclusive interval"):
        load_gff3(gff)
