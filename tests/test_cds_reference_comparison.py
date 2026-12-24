from pathlib import Path
import importlib.util

MODULE_PATH = Path(__file__).resolve().parents[1] / "study" / "scripts" / "compare_cds_to_ncbi.py"
SPEC = importlib.util.spec_from_file_location("compare_cds_to_ncbi", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def write(path: Path, content: str) -> Path:
    path.write_text(content, encoding="utf-8")
    return path


def fixture_inputs(tmp_path: Path, *, duplicate_alias: bool = False):
    prediction = write(tmp_path / "pred.fna", ">pred1\nATGGCTTAA\n")
    cds = write(tmp_path / "cds.fna", ">cds1\nATGGCTTAA\n")
    protein = write(tmp_path / "protein.faa", ">prot1\nMA\n")
    rna = write(tmp_path / "rna.fna", ">rna1\nATGGCTTAA\n")
    gff = write(tmp_path / "ref.gff3",
        "##gff-version 3\nchr1\tNCBI\tgene\t1\t9\t.\t+\t.\tID=gene1\n"
        "chr1\tNCBI\tmRNA\t1\t9\t.\t+\t.\tID=transcript-feature-1;Parent=gene1;transcript_id=XM_1.1\n")
    rows = (
        "prediction_id\treference_cds_id\treference_protein_id\treference_rna_id"
        "\treference_gene_id\treference_gff_transcript_id\n"
    )
    rows += "pred1\tcds1\tprot1\trna1\tgene1\ttranscript-feature-1\n"
    if duplicate_alias:
        rows += "pred1\tcds1\tprot1\trna1\tgene1\ttranscript-feature-1\n"
    alias = write(tmp_path / "aliases.tsv", rows)
    return prediction, cds, protein, rna, gff, alias


def test_exact_cds_translation_and_annotation_relationship(tmp_path):
    inputs = fixture_inputs(tmp_path)
    result = MODULE.compare_species("arabidopsis", *inputs)
    summary = result["summary"]
    assert summary["unique_one_to_one_mappings"] == 1
    assert summary["exact_sequence_matches"] == 1
    assert summary["exact_match_rate_among_mapped"] == 1.0
    assert summary["frame_failures_among_mapped"] == 0
    assert summary["internal_stop_records_among_mapped"] == 0
    assert summary["translation_protein_mismatches"] == 0
    assert summary["transcript_gene_relationship_mismatches"] == 0
    row = result["records"][0]
    assert row["reference_rna_id"] == "rna1"
    assert row["reference_gff_transcript_id"] == "transcript-feature-1"
    assert row["transcript_parent_gene_match"] is True
    assert row["sequence_status"] == "exact_match"


def test_duplicate_alias_is_not_counted_as_unique_mapping(tmp_path):
    inputs = fixture_inputs(tmp_path, duplicate_alias=True)
    result = MODULE.compare_species("rice", *inputs)
    assert result["summary"]["unique_one_to_one_mappings"] == 0
    assert result["summary"]["duplicate_or_ambiguous_alias_rows"] == 2
    assert any(row["category"] == "duplicate_prediction_alias"
               for row in result["exceptions"])


def test_duplicate_fasta_identifier_is_preserved_as_exception(tmp_path):
    inputs = list(fixture_inputs(tmp_path))
    inputs[0] = write(tmp_path / "pred.fna", ">pred1\nATGGCTTAA\n>pred1 duplicate\nATGGCTTAA\n")
    result = MODULE.compare_species("rice", *inputs)
    assert result["summary"]["duplicate_prediction_fasta_identifiers"] == 1
    assert any(row["category"] == "duplicate_prediction_fasta_id"
               for row in result["exceptions"])


def test_legacy_alias_without_gff_transcript_column_still_works(tmp_path):
    inputs = list(fixture_inputs(tmp_path))
    alias = write(
        tmp_path / "legacy_aliases.tsv",
        "prediction_id\treference_cds_id\treference_protein_id\treference_rna_id\treference_gene_id\n"
        "pred1\tcds1\tprot1\trna1\tgene1\n",
    )
    inputs[-1] = alias
    inputs[4] = write(
        tmp_path / "legacy.gff3",
        "##gff-version 3\nchr1\tNCBI\tgene\t1\t9\t.\t+\t.\tID=gene1\n"
        "chr1\tNCBI\tmRNA\t1\t9\t.\t+\t.\tID=rna1;Parent=gene1\n",
    )
    result = MODULE.compare_species("rice", *inputs)
    assert result["records"][0]["transcript_parent_gene_match"] is True




def test_gff3_relationship_index_ignores_exon_and_region_rows(tmp_path):
    gff = tmp_path / "large-style.gff3"
    tab = chr(9)
    newline = chr(10)
    records = [
        "##gff-version 3",
        tab.join(["chr1", "NCBI", "region", "1", "100", ".", "+", ".", "ID=region1"]),
        tab.join(["chr1", "NCBI", "gene", "1", "100", ".", "+", ".", "ID=gene1"]),
        tab.join(["chr1", "NCBI", "mRNA", "1", "100", ".", "+", ".", "ID=tx1;Parent=gene1"]),
        tab.join(["chr1", "NCBI", "exon", "1", "30", ".", "+", ".", "ID=exon1;Parent=tx1"]),
    ]
    gff.write_text(newline.join(records) + newline, encoding="utf-8")
    parents, gene_ids = MODULE.parse_gff3(gff)
    assert parents == {"tx1": {"gene1"}}
    assert gene_ids == {"gene1"}
