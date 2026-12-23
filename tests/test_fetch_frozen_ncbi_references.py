import hashlib
import importlib.util
import json
from pathlib import Path
import zipfile

import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "study" / "scripts" / "fetch_frozen_ncbi_references.py"
SPEC = importlib.util.spec_from_file_location("fetch_frozen_ncbi_references", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def _fixture(tmp_path):
    accession = "GCF_001433935.1"
    files = {
        "cds": ("cds_from_genomic.fna", b">cds\nATG\n"),
        "protein": ("protein.faa", b">protein\nM\n"),
        "rna": ("rna.fna", b">rna\nATG\n"),
        "gff3": ("genomic.gff", b"##gff-version 3\n"),
    }
    expected = {}
    for kind, (name, payload) in files.items():
        expected[kind] = {
            "path": f"study/data/raw/rice/package/ncbi_dataset/data/{accession}/{name}",
            "bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
        }
    record = {
        "group": "rice",
        "accession": accession,
        "taxid": 39947,
        "assembly_name": "IRGSP-1.0",
        "required_data_files": expected,
    }
    archive_path = tmp_path / "package.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        assembly_report = {
            "accession": accession,
            "organism": {"taxId": 39947},
            "assemblyInfo": {
                "assemblyAccession": accession,
                "assemblyName": "IRGSP-1.0",
                "assemblyLevel": "Chromosome",
                "releaseDate": "2015-10-10",
            },
        }
        archive.writestr(
            "ncbi_dataset/data/assembly_data_report.jsonl",
            json.dumps(assembly_report) + "\n",
        )
        for _kind, (name, payload) in files.items():
            archive.writestr(f"ncbi_dataset/data/{accession}/{name}", payload)
    return record, archive_path, files


def test_extracts_each_reference_only_after_size_and_sha_verification(tmp_path):
    record, archive, files = _fixture(tmp_path)
    result = MODULE.extract_verified_reference_files(archive, record, tmp_path / "out")
    assert result["assembly_report"]["accession"] == record["accession"]
    assert set(result["files"]) == {"cds", "protein", "rna", "gff3"}
    for kind, (name, payload) in files.items():
        path = Path(result["files"][kind]["path"])
        assert path.name == name
        assert path.read_bytes() == payload


def test_checksum_mismatch_is_rejected_and_temp_file_removed(tmp_path):
    record, archive, _files = _fixture(tmp_path)
    record["required_data_files"]["cds"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="SHA-256"):
        MODULE.extract_verified_reference_files(archive, record, tmp_path / "out")
    assert not list((tmp_path / "out").rglob("*.tmp"))


def test_assembly_taxid_mismatch_is_rejected(tmp_path):
    record, archive, _files = _fixture(tmp_path)
    record["taxid"] = 3702
    with pytest.raises(ValueError, match="taxid/name mismatch"):
        MODULE.extract_verified_reference_files(archive, record, tmp_path / "out")


def test_manifest_loader_requires_exact_versioned_assembly_and_file_hashes(tmp_path):
    record, _archive, _files = _fixture(tmp_path)
    manifest = tmp_path / "datasets.yaml"
    manifest.write_text(
        "assemblies:\n"
        "  - group: rice\n"
        "    accession: GCF_001433935.1\n"
        "    taxid: 39947\n"
        "    assembly_name: IRGSP-1.0\n"
        "    verified_assembly_report:\n"
        "      accession: GCF_001433935.1\n"
        "      taxid: 39947\n"
        "    ftp_directory_url: https://ftp.ncbi.nlm.nih.gov/example/\n"
        "    required_data_files:\n" +
        "".join(
            f"      {kind}:\n        path: {row['path']}\n        bytes: {row['bytes']}\n        sha256: {row['sha256']}\n"
            for kind, row in record["required_data_files"].items()
        ),
        encoding="utf-8",
    )
    assert MODULE.load_manifest(manifest, ["rice"])["rice"]["accession"] == "GCF_001433935.1"

    manifest.write_text(manifest.read_text().replace("GCF_001433935.1", "GCF_001433935.2"))
    with pytest.raises(ValueError, match="manifest selector mismatch"):
        MODULE.load_manifest(manifest, ["rice"])



def test_fetch_refuses_ncbi_datasets_version_different_from_freeze(tmp_path, monkeypatch):
    record, _archive, _files = _fixture(tmp_path)
    record["verified_assembly_report"] = {
        "accession": record["accession"],
        "taxid": record["taxid"],
    }
    record["ftp_directory_url"] = "https://ftp.ncbi.nlm.nih.gov/example/"
    manifest = tmp_path / "datasets.yaml"
    manifest.write_text(
        MODULE.yaml.safe_dump({
            "datasets_cli_version": "datasets version: 18.44.1",
            "assemblies": [record],
        }),
        encoding="utf-8",
    )

    class VersionResult:
        stdout = "datasets version: 18.30.1\n"
        stderr = ""
        returncode = 0

    monkeypatch.setattr(MODULE.subprocess, "run", lambda *args, **kwargs: VersionResult())
    with pytest.raises(ValueError, match="CLI version mismatch"):
        MODULE.fetch(["rice"], manifest, "datasets", tmp_path / "references")
