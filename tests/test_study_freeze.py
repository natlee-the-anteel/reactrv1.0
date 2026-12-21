"""Tests for the fixed NCBI assembly study design and checksum helper."""
import hashlib
import importlib.util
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
    assert module.INCLUDES == "genome,gff3,rna,cds,protein"


def test_sha256_file_matches_standard_digest(tmp_path):
    path = tmp_path / "input.bin"
    path.write_bytes(b"REACTR study provenance\n")
    assert module.sha256_file(path) == hashlib.sha256(path.read_bytes()).hexdigest()


def test_assembly_report_rejects_wrong_accession(tmp_path):
    report = tmp_path / "assembly_data_report.jsonl"
    report.write_text('{"assembly_accession":"GCF_000001735.4"}', encoding="utf-8")
    module.verify_report(report, "GCF_000001735.4")
    try:
        module.verify_report(report, "GCF_001433935.1")
    except ValueError:
        pass
    else:
        raise AssertionError("mismatched assembly accession was accepted")
