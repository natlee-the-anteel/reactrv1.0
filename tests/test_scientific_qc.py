import json
from bin.scientific_qc import add_design_status, gene_model_qc, write_gene_model_qc


def test_gene_model_qc_reports_gff_and_cds_flags(tmp_path):
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "chr1\ttest\tmRNA\t1\t12\t.\t+\t.\tID=tx1\n"
        "chr1\ttest\texon\t1\t6\t.\t+\t.\tID=e1;Parent=tx1\n"
        "chr1\ttest\texon\t5\t12\t.\t+\t.\tID=e2;Parent=tx1\n"
        "chr1\ttest\texon\t20\t22\t.\t+\t.\tID=e3;Parent=missing\n"
    )
    cds = tmp_path / "cds.fa"
    cds.write_text(">complete\nATGTAA\n>bad\nATGTAGTGA\n")
    report = gene_model_qc(gff, cds)
    assert any(row["check"] == "exon_overlap" for row in report["gff_anomalies"])
    assert any(row["check"] == "missing_parent" for row in report["gff_anomalies"])
    assert report["sequence_checks"][0]["terminal_stop_present"] is True
    assert report["sequence_checks"][1]["internal_stop_codon_positions"] == [2]
    assert "not biological validation" in report["interpretation"]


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
