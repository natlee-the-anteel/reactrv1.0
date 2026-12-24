import json
from collections import Counter

from bin.scientific_qc import add_design_status, gene_model_qc, write_gene_model_qc


def test_gene_model_qc_reports_gff_and_cds_flags(tmp_path):
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=tx1;Parent=g1\n"
        "chr1\ttest\texon\t1\t6\t.\t+\t.\tID=e1;Parent=tx1\n"
        "chr1\ttest\texon\t5\t12\t.\t+\t.\tID=e2;Parent=tx1\n"
        "chr1\ttest\tCDS\t1\t12\t.\t+\t0\tID=cds1;Parent=tx1\n"
        "chr1\ttest\texon\t20\t22\t.\t+\t.\tID=e3;Parent=missing\n"
    )
    cds = tmp_path / "cds.fa"
    cds.write_text(">complete\nATGTAA\n>bad\nATGTAGTGA\n")
    report = gene_model_qc(gff, cds)
    overlap_rows = [row for row in report["gff_anomalies"] if row["check"] == "exon_overlap"]
    assert len(overlap_rows) == 1
    assert "e1" in overlap_rows[0]["detail"] and "e2" in overlap_rows[0]["detail"]
    assert not any("cds1" in row["detail"] for row in overlap_rows)
    assert any(row["check"] == "missing_parent" for row in report["gff_anomalies"])
    assert report["gff_anomaly_counts"] == dict(Counter(row["check"] for row in report["gff_anomalies"]))
    assert report["sequence_checks"][0]["terminal_stop_present"] is True
    assert report["sequence_checks"][1]["internal_stop_codon_positions"] == [2]
    assert "not biological validation" in report["interpretation"]


def test_overlapping_isoform_features_are_not_cross_compared(tmp_path):
    gff = tmp_path / "isoforms.gff3"
    gff.write_text(
        "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t20\t.\t+\t.\tID=tx1;Parent=g1\n"
        "chr1\ttest\tmRNA\t5\t25\t.\t+\t.\tID=tx2;Parent=g1\n"
        "chr1\ttest\texon\t1\t10\t.\t+\t.\tID=tx1e1;Parent=tx1\n"
        "chr1\ttest\texon\t5\t15\t.\t+\t.\tID=tx2e1;Parent=tx2\n"
    )
    cds = tmp_path / "cds.fa"
    cds.write_text(">x\nATGTAA\n")
    report = gene_model_qc(gff, cds)
    assert not any(row["check"] == "exon_overlap" for row in report["gff_anomalies"])


def test_nested_exon_overlaps_are_all_detected(tmp_path):
    gff = tmp_path / "nested.gff3"
    gff.write_text(
        "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=tx1\n"
        "chr1\ttest\texon\t1\t100\t.\t+\t.\tID=e1;Parent=tx1\n"
        "chr1\ttest\texon\t2\t3\t.\t+\t.\tID=e2;Parent=tx1\n"
        "chr1\ttest\texon\t4\t5\t.\t+\t.\tID=e3;Parent=tx1\n"
    )
    cds = tmp_path / "cds.fa"
    cds.write_text(">x\nATGTAA\n")
    report = gene_model_qc(gff, cds)
    overlaps = [row for row in report["gff_anomalies"] if row["check"] == "exon_overlap"]
    assert len(overlaps) == 2


def test_qc_writer_and_design_status_are_machine_readable(tmp_path):
    gff, cds, out = tmp_path / "a.gff3", tmp_path / "a.fa", tmp_path / "report.json"
    gff.write_text("")
    cds.write_text(">x\nATGAAATAA\n")
    write_gene_model_qc(gff, cds, out)
    assert json.loads(out.read_text())["report_type"] == "gene_model_qc"
    status = tmp_path / "primer.status.json"
    add_design_status(out, status, "primer")
    payload = json.loads(status.read_text())
    assert payload["status"] == "in_silico_prediction"
    assert payload["experimentally_validated"] is False
