from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from gff_utils import sort_gff3_lines


def test_gff_sort_is_coordinate_ordered_and_parent_first():
    rows = [
        "chr2\tsrc\tCDS\t20\t30\t.\t+\t0\tID=cds2\n",
        "chr1\tsrc\tmRNA\t10\t40\t.\t+\t.\tID=tx1\n",
        "chr1\tsrc\tgene\t10\t50\t.\t+\t.\tID=g1\n",
        "chr1\tsrc\tCDS\t10\t20\t.\t+\t0\tID=cds1\n",
    ]

    assert sort_gff3_lines(rows) == [rows[2], rows[1], rows[3], rows[0]]


def test_gff_sort_retains_malformed_rows_deterministically():
    rows = [
        "malformed-z\n",
        "chr1\tsrc\tgene\t5\t10\t.\t+\t.\tID=g1\n",
        "malformed-a\n",
    ]

    assert sort_gff3_lines(rows) == [rows[1], rows[2], rows[0]]


def test_annotation_db_logs_count_value_not_count_tuple_length():
    source = (ROOT / "LoadDatasets_modules" / "03_annotation_db.smk").read_text()
    assert 'fetchone()[0]' in source
    assert 'len(db.conn.execute' not in source


def test_promoter_extraction_uses_and_closes_indexed_fasta():
    source = (ROOT / "modules" / "07_annotation.smk").read_text()
    promoter_rule = source.split("rule extract_promoters:", 1)[1].split("rule meme_promoters:", 1)[0]
    assert 'SeqIO.index(input.genome, "fasta")' in promoter_rule
    assert "genome_index.close()" in promoter_rule
    assert "SeqIO.to_dict" not in promoter_rule


def test_indexing_module_header_matches_filename():
    source = (ROOT / "LoadDatasets_modules" / "08_indexing.smk").read_text()
    assert source.startswith("# LoadDatasets_modules/08_indexing.smk")
