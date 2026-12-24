import hashlib
import importlib.util
import io
import json
import tarfile
from pathlib import Path

import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "study" / "scripts" / "archive_orthodb_raw.py"
SPEC = importlib.util.spec_from_file_location("archive_orthodb_raw", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def _fixture(tmp_path):
    repo = tmp_path / "repo"
    output = tmp_path / "bundle"
    provenance_path = repo / "study/data/processed/orthodb_provenance.json"
    compact = [
        "study/data/processed/orthodb_groups.tsv",
        "study/data/processed/orthodb_gene_map.tsv",
        "study/data/processed/orthodb_reference.tsv",
        "study/data/processed/query_families.fasta",
        "benchmarks/reference/manifest.json",
    ]
    responses = {
        "https://data.orthodb.org/v11/search?level=33090&skip=0": b'{"data":["g1"]}\n',
        "https://data.orthodb.org/v11/orthologs?id=g1": b'{"data":[{"gene_id":"m1"}]}\n',
        "https://data.orthodb.org/v11/fasta?id=g1": b">m1\nMAAA\n",
    }
    entries = []
    pages = []
    for index, (url, payload) in enumerate(responses.items()):
        endpoint = url.rsplit("/", 1)[-1].split("?", 1)[0]
        path = f"study/data/raw/orthodb_v11/{endpoint}/record_{index}.dat"
        record = {
            "path": path,
            "url": url,
            "endpoint": endpoint,
            "parameters": {"fixture": index},
            "bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
        }
        (pages if endpoint == "search" else entries).append(record)
    raw_files = [
        {"path": item["path"], "bytes": item["bytes"], "sha256": item["sha256"]}
        for item in pages + entries
    ]
    provenance = {
        "release": "v11.0",
        "api_base": "https://data.orthodb.org/v11",
        "pagination": {"pages": pages},
        "requests": entries,
        "raw_files": raw_files,
        "selection": {"selected_groups": 1, "selected_group_ids": ["g1"]},
    }
    provenance_path.parent.mkdir(parents=True)
    provenance_path.write_text(json.dumps(provenance), encoding="utf-8")
    for relative in compact:
        path = repo / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("fixture\n", encoding="utf-8")
    return repo, output, provenance, responses, compact


def test_replays_every_paginated_and_group_request_with_exact_hashes(tmp_path, monkeypatch):
    repo, output, provenance, responses, compact = _fixture(tmp_path)
    monkeypatch.setattr(MODULE, "fetch_bytes", lambda url, **kwargs: responses[url])
    monkeypatch.setattr(MODULE.time, "sleep", lambda _seconds: None)

    summary = MODULE.replay(repo, output, sleep_fn=lambda _seconds: None)

    assert summary["raw_request_count"] == 3
    assert summary["raw_bytes_total"] == sum(len(value) for value in responses.values())
    assert len(summary["raw_files"]) == 3
    for row in summary["raw_files"]:
        path = output / row["path"]
        assert path.is_file()
        assert path.stat().st_size == row["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
        assert row["matches_frozen_provenance"] is True
    for relative in compact:
        assert (output / relative).is_file()
    report = json.loads((output / "ORTHODB-RAW-ARCHIVE-VERIFICATION.json").read_text())
    assert report["source_provenance_sha256"] == hashlib.sha256(
        (repo / "study/data/processed/orthodb_provenance.json").read_bytes()
    ).hexdigest()


def test_refuses_any_upstream_raw_response_checksum_drift(tmp_path, monkeypatch):
    repo, output, provenance, responses, _compact = _fixture(tmp_path)
    first_url = next(iter(responses))
    changed = dict(responses)
    changed[first_url] = b'{"data":["changed"]}\n'
    monkeypatch.setattr(MODULE, "fetch_bytes", lambda url, **kwargs: changed[url])
    with pytest.raises(ValueError, match="Raw response drift"):
        MODULE.replay(repo, output, sleep_fn=lambda _seconds: None)


def test_requires_exactly_all_raw_files_and_versioned_v11_urls(tmp_path):
    _repo, _output, provenance, _responses, _compact = _fixture(tmp_path)
    bad = dict(provenance)
    bad["requests"] = list(bad["requests"])[:-1]
    with pytest.raises(ValueError, match="does not reconcile"):
        MODULE.request_records(bad)

    bad = dict(provenance)
    bad["requests"] = [dict(row) for row in provenance["requests"]]
    bad["requests"][0]["url"] = "https://data.orthodb.org/current/orthologs?id=g1"
    with pytest.raises(ValueError, match="versioned OrthoDB URL"):
        MODULE.request_records(bad)


def test_replays_from_original_raw_tarball_without_network(tmp_path, monkeypatch):
    repo, output, provenance, responses, _compact = _fixture(tmp_path)
    source = tmp_path / "original-orthodb-raw.tar.gz"
    with tarfile.open(source, "w:gz") as archive:
        records = [*provenance["pagination"]["pages"], *provenance["requests"]]
        for record in records:
            relative = Path(record["path"]).relative_to("study/data/raw")
            member_name = relative.as_posix()
            payload = responses[record["url"]]
            info = tarfile.TarInfo(name=member_name)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))

    def unexpected_network(*_args, **_kwargs):
        pytest.fail("network fetch must not be attempted when a frozen archive is supplied")

    monkeypatch.setattr(MODULE, "fetch_bytes", unexpected_network)
    summary = MODULE.replay(
        repo,
        output,
        sleep_fn=lambda _seconds: None,
        source_archive_tar_gz=source,
        source_workflow_run_id=1234,
        source_artifact_id=5678,
        source_artifact_name="reactr-orthodb-v11-raw-1234",
    )

    assert summary["raw_request_count"] == 3
    assert "original raw-freeze artifact" in summary["verification_source"]
    assert all(row["matches_frozen_provenance"] for row in summary["raw_files"])
    original = summary["original_raw_freeze_artifact"]
    assert original["workflow_run_id"] == 1234
    assert original["artifact_id"] == 5678
    assert original["artifact_name"] == "reactr-orthodb-v11-raw-1234"
    assert original["bytes"] == source.stat().st_size
    assert original["sha256"] == MODULE.sha256_file(source)
    assert (output / "ORTHODB-RAW-ARCHIVE-VERIFICATION.json").is_file()
