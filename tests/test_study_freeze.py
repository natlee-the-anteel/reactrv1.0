"""Tests for exact accession, taxon, package and checksum validation."""
import hashlib
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "study" / "scripts" / "freeze_ncbi_assemblies.py"
spec = importlib.util.spec_from_file_location("freeze_ncbi_assemblies", SCRIPT)
module = importlib.util.module_from_spec(spec)
assert spec and spec.loader
spec.loader.exec_module(module)


def test_study_accessions_and_taxids_are_fixed():
    assert module.ASSEMBLIES["arabidopsis"]["taxid"] == 3702
    assert module.ASSEMBLIES["arabidopsis"]["accession"] == "GCF_000001735.4"
    assert module.ASSEMBLIES["rice"]["taxid"] == 39947
    assert module.ASSEMBLIES["rice"]["accession"] == "GCF_001433935.1"
    assert module.INCLUDES == ("genome", "gff3", "rna", "cds", "protein")


def test_sha256_file_matches_standard_digest(tmp_path):
    path = tmp_path / "input.bin"
    path.write_bytes(b"REACTR study provenance\n")
    assert module.sha256_file(path) == hashlib.sha256(path.read_bytes()).hexdigest()


def _write_report(path, accession="GCF_000001735.4", taxid=3702, assembly="TAIR10.1"):
    path.write_text(json.dumps({
        "accession": accession,
        "organism": {"taxId": taxid},
        "assemblyInfo": {"assemblyName": assembly, "assemblyLevel": "Chromosome"},
    }) + "\n", encoding="utf-8")


def test_assembly_report_verifies_accession_taxid_and_name(tmp_path):
    report = tmp_path / "assembly_data_report.jsonl"
    _write_report(report)
    result = module.verify_report(report, "GCF_000001735.4", 3702, "TAIR10.1")
    assert result["taxid"] == 3702
    assert result["assembly_name"] == "TAIR10.1"


def test_assembly_report_rejects_wrong_accession_taxid_and_name(tmp_path):
    import pytest
    report = tmp_path / "assembly_data_report.jsonl"
    _write_report(report)
    with pytest.raises(ValueError, match="exactly one"):
        module.verify_report(report, "GCF_001433935.1", 39947, "IRGSP-1.0")
    with pytest.raises(ValueError, match="taxid"):
        module.verify_report(report, "GCF_000001735.4", 39947, "TAIR10.1")
    with pytest.raises(ValueError, match="assembly name"):
        module.verify_report(report, "GCF_000001735.4", 3702, "not-TAIR10.1")


def test_required_package_file_types_are_enforced(tmp_path):
    names = ["genomic.fna", "genomic.gff", "rna.fna", "cds.fna", "protein.faa"]
    paths = []
    for name in names:
        path = tmp_path / name
        path.write_text("data", encoding="utf-8")
        paths.append(path)
    selected = module.required_files(paths, "GCF_000001735.4")
    assert set(selected) == {"genome", "gff3", "rna", "cds", "protein"}
    with __import__("pytest").raises(ValueError, match="missing required"):
        module.required_files(paths[:-1], "GCF_000001735.4")


def test_required_package_files_must_be_nonempty(tmp_path):
    paths = []
    for name in ["genomic.fna", "genomic.gff", "rna.fna", "cds.fna", "protein.faa"]:
        path = tmp_path / name
        path.write_text("", encoding="utf-8")
        paths.append(path)
    with __import__("pytest").raises(ValueError, match="empty file"):
        module.required_files(paths, "GCF_000001735.4")


def test_ftp_path_is_built_from_exact_accession():
    assert module.ftp_directory_url("GCF_001433935.1", "IRGSP-1.0") == (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/"
        "GCF_001433935.1_IRGSP-1.0/"
    )


def test_package_md5_is_verified_when_present(tmp_path):
    payload = tmp_path / "ncbi_dataset" / "data" / "GCF_000001735.4" / "protein.faa"
    payload.parent.mkdir(parents=True)
    payload.write_bytes(b"MAAA\n")
    digest = hashlib.md5(payload.read_bytes(), usedforsecurity=False).hexdigest()
    manifest = tmp_path / "md5sum.txt"
    manifest.write_text(
        f"{digest}  ./ncbi_dataset/data/GCF_000001735.4/protein.faa\n",
        encoding="utf-8",
    )
    assert module.verify_package_md5(tmp_path)["verified_files"] == 1
    manifest.write_text("0" * 32 + "  ./ncbi_dataset/data/GCF_000001735.4/protein.faa\n")
    with __import__("pytest").raises(ValueError, match="MD5 mismatch"):
        module.verify_package_md5(tmp_path)

def test_nucleotide_file_classification_prefers_specific_suffixes():
    assert module.classify_file(Path("GCF_000001735.4_TAIR10.1_genomic.fna")) == "genome"
    assert module.classify_file(Path("cds_from_genomic.fna")) == "cds"
    assert module.classify_file(Path("rna_from_genomic.fna")) == "rna"
    assert module.classify_file(Path("genomic.gff")) == "gff3"
