import json
from pathlib import Path
from run_provenance import (
    build_manifest, sha256_file, write_download_record, write_manifest,
)

def test_checksum_and_stable_fields(tmp_path):
    f=tmp_path/"genome.fna"; f.write_text(">x\nACGT\n")
    assert sha256_file(f) == "a0c8300d20406634656296e963816d90c63d8e08d74d477ec7cfcb514e013140"
    a=build_manifest(group="base", taxid=3702, accession="GCA_000001735.2",
                     files={"genome":f}, config={"api_token":"dont-show","threads":4},
                     workflow_sha="abc", generated_at="fixed")
    b=build_manifest(group="base", taxid=3702, accession="GCA_000001735.2",
                     files={"genome":f}, config={"api_token":"dont-show","threads":4},
                     workflow_sha="abc", generated_at="fixed")
    assert a == b
    assert a["configuration"]["api_token"] == "<redacted>"
    assert "dont-show" not in json.dumps(a)
    assert a["inputs"]["genome"]["bytes"] == f.stat().st_size

def test_write_manifest_is_json(tmp_path):
    f=tmp_path/"input"; f.write_text("fixture")
    out=tmp_path/"nested"/"provenance_manifest.json"
    write_manifest(out, group="target", taxid=1, accession="GCA_1.1",
                   files={"input":f}, config={}, workflow_sha="abc", generated_at="fixed")
    assert json.loads(out.read_text())["schema_version"] == "1.0.0"


def test_download_record_captures_bundle_assets_and_resolved_accession(tmp_path):
    import zipfile

    extracted = tmp_path / "extracted"
    data = extracted / "ncbi_dataset" / "data"
    data.mkdir(parents=True)
    report = data / "data_report.json"
    report.write_text(
        json.dumps({"reports": [{"assembly_info": {"assembly_accession": "GCA_123.1", "assembly_level": "Complete Genome", "bioproject_accession": "PRJNA1"}}]})
    )
    genome = data / "GCA_123.1" / "genomic.fna"
    genome.parent.mkdir()
    genome.write_text(">chr1\nACGT\n")
    bundle = tmp_path / "bundle.zip"
    with zipfile.ZipFile(bundle, "w") as archive:
        archive.write(report, "ncbi_dataset/data/data_report.json")
        archive.write(genome, "ncbi_dataset/data/GCA_123.1/genomic.fna")

    record_path = tmp_path / "download_provenance.json"
    record = write_download_record(
        record_path,
        bundle_path=bundle,
        extracted_dir=extracted,
        requested_accession=None,
        taxid=123,
        download_started_at="2026-01-01T00:00:00+00:00",
        download_completed_at="2026-01-01T00:01:00+00:00",
    )
    assert record["bundle"]["sha256"] == sha256_file(bundle)
    assert record["assets"]["ncbi_dataset/data/GCA_123.1/genomic.fna"]["bytes"] == 11
    assert record["resolved_assembly_accession"] == "GCA_123.1"
    assert record["ncbi_data_report"]["reports"][0]["assembly_info"]["assembly_level"] == "Complete Genome"
    assert json.loads(record_path.read_text()) == record


def test_manifest_includes_download_provenance(tmp_path):
    source = tmp_path / "input.fa"
    source.write_text(">x\nACGT\n")
    download = {
        "download_completed_at": "fixed",
        "resolved_assembly_accession": "GCA_123.1",
        "assets": {"genome.fna": {"sha256": "abc", "bytes": 8}},
    }
    manifest = build_manifest(
        group="target",
        taxid=123,
        accession=None,
        files={"genome": source},
        config={"threads": 2},
        workflow_sha="abc",
        generated_at="fixed",
        download_record=download,
    )
    assert manifest["assembly"]["resolved_assembly_accession"] == "GCA_123.1"
    assert manifest["download"] == download


def test_taxon_discovery_rejects_ambiguous_assembly_report(tmp_path):
    import pytest

    extracted = tmp_path / "extracted"
    data = extracted / "ncbi_dataset" / "data"
    data.mkdir(parents=True)
    (data / "data_report.json").write_text(json.dumps({
        "reports": [
            {"assembly_info": {"assembly_accession": "GCA_123.1"}},
            {"assembly_info": {"assembly_accession": "GCA_456.1"}},
        ]
    }))
    bundle = tmp_path / "bundle.zip"
    bundle.write_bytes(b"fixture bundle")
    with pytest.raises(ValueError, match="exactly one assembly"):
        write_download_record(
            tmp_path / "download_provenance.json",
            bundle_path=bundle,
            extracted_dir=extracted,
            requested_accession=None,
            taxid=123,
            download_started_at="fixed",
            download_completed_at="fixed",
        )


def test_only_generated_at_varies_between_identical_runs(tmp_path):
    source = tmp_path / "input.fa"
    source.write_text(">x\\nACGT\\n")
    kwargs = {
        "group": "target",
        "taxid": 123,
        "accession": "GCA_123.1",
        "files": {"genome": source},
        "config": {"threads": 2},
        "workflow_sha": "abc",
    }
    first = build_manifest(**kwargs, generated_at="2026-01-01T00:00:00+00:00")
    second = build_manifest(**kwargs, generated_at="2026-01-02T00:00:00+00:00")
    assert first["generated_at"] != second["generated_at"]
    first.pop("generated_at")
    second.pop("generated_at")
    assert first == second
