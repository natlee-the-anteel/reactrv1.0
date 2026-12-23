import importlib.util
from pathlib import Path

MODULE_PATH = Path(__file__).resolve().parents[1] / "study" / "scripts" / "reconstruct_study_cds.py"
SPEC = importlib.util.spec_from_file_location("reconstruct_study_cds", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def _inputs(tmp_path):
    genome = tmp_path / "genome.fna"
    genome.write_text(">chr1\nATGAAATAA\n")
    gff = tmp_path / "annotation.filtered.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tNCBI\tgene\t1\t9\t.\t+\t.\tID=gene1\n"
        "chr1\tNCBI\tmRNA\t1\t9\t.\t+\t.\tID=tx1;Parent=gene1\n"
        "chr1\tNCBI\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=tx1;protein_id=NP_1.1\n"
    )
    return genome, gff


def test_reconstructs_using_shared_algorithm_and_compares_archived_cds(tmp_path):
    genome, gff = _inputs(tmp_path)
    archived = tmp_path / "archived.fasta"
    archived.write_text(">NP_1.1 cds=true initial_phase=0\nATGAAATAA\n")
    output = tmp_path / "rice.cds.fasta"
    report_dir = tmp_path / "reports"
    summary = MODULE.reconstruct(
        "rice", genome, gff, output, report_dir, archived
    )
    assert summary["reconstructed_cds_records"] == 1
    assert summary["archived_workflow_cds_comparison"]["identical"] is True
    assert MODULE.read_fasta(output) == {"NP_1.1": "ATGAAATAA"}
    assert (report_dir / "rice_reconstruction_summary.json").is_file()


def test_archived_cds_mismatch_is_not_reported_as_reproduction(tmp_path):
    genome, gff = _inputs(tmp_path)
    archived = tmp_path / "archived.fasta"
    archived.write_text(">NP_1.1\nATGAAACCC\n")
    result = MODULE.reconstruct(
        "rice", genome, gff, tmp_path / "out.fasta", tmp_path / "reports", archived
    )
    assert result["archived_workflow_cds_comparison"]["identical"] is False
    assert result["exit_code"] == 4


def test_strand_conflict_and_out_of_bounds_exclusions_are_separately_reported(tmp_path):
    genome = tmp_path / "genome.fna"
    genome.write_text(">chr1\nATGAAATAA\n")
    gff = tmp_path / "annotation.gff3"
    gff.write_text(
        "chr1\tNCBI\tCDS\t1\t3\t.\t+\t0\tParent=tx1;protein_id=bad.1\n"
        "chr1\tNCBI\tCDS\t4\t6\t.\t-\t0\tParent=tx1;protein_id=bad.1\n"
        "chr1\tNCBI\tCDS\t8\t12\t.\t+\t0\tParent=tx2;protein_id=bad.2\n"
    )
    summary = MODULE.reconstruct(
        "rice", genome, gff, tmp_path / "out.fasta", tmp_path / "reports"
    )
    assert summary["strand_conflict_exclusions"] == 1
    assert summary["out_of_bounds_exclusions"] == 1
    assert MODULE.read_fasta(tmp_path / "out.fasta") == {}
