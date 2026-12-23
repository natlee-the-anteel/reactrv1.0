import hashlib
import json
from pathlib import Path

import pytest

# The staged-input implementation is introduced by PR #116. Keep this
# regression suite visible but explicitly skipped until that dependency lands
# on the base branch; it will execute automatically once the module is present.
_staging = pytest.importorskip(
    "benchmarks.stage_benchmark_inputs",
    reason="staged-input implementation is provided by PR #116",
)
SELECTORS = _staging.SELECTORS
stage = _staging.stage


def _build_archive(tmp_path):
    archive = tmp_path / "archive" / "20261223T040010Z"
    (archive / "work").mkdir(parents=True)
    manifest = {
        "status": "completed",
        "blockers": [],
        "stages": [{"name": "full_two_species_workflow", "status": "passed"}],
        "repository": {"commit": "1e9e0d17b9a357dac9a4b14425139aa04ea67a1a"},
        "study": "REACTR Arabidopsis-rice two-species workflow",
        "study_selectors": SELECTORS,
        "config": {"path": "study/config/reactr.yaml", "sha256": "a" * 64},
        "commands": [{
            "command": "snakemake --snakefile workflow/Snakefile --rerun-incomplete all",
            "exit_code": 0,
            "started_at_utc": "2026-12-23T04:00:18Z",
            "completed_at_utc": "2026-12-23T07:22:31Z",
        }],
    }
    (archive / "run_manifest.json").write_text(json.dumps(manifest))
    for group, selector in SELECTORS.items():
        genome = archive / f"work/data/genome/{group}/genome.fna"
        annotation = archive / f"work/data/genome/{group}/annotation.gff3"
        download = archive / f"work/data/genome/{group}/download_provenance.json"
        protein = archive / f"work/data/proteome/{group}/proteins.faa"
        for path in (genome, annotation, protein):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f">{group}\nACGT\n")
        download.parent.mkdir(parents=True, exist_ok=True)
        download.write_text(json.dumps({
            "requested_assembly_accession": selector["assembly_accession"],
            "taxid": str(selector["taxon_id"]),
        }))
    return archive


def test_stages_exact_base_and_target_inputs_with_checksums(tmp_path):
    archive = _build_archive(tmp_path)
    output = tmp_path / "stage"
    result = stage(archive, output)
    assert result["source_run"]["source_commit"] == "1e9e0d17b9a357dac9a4b14425139aa04ea67a1a"
    assert set(result["staged_inputs"]) == {
        "base.genome", "base.annotation", "base.download_provenance", "base.proteome",
        "target.genome", "target.annotation", "target.download_provenance", "target.proteome",
    }
    for name, record in result["staged_inputs"].items():
        staged_path = output / record["staged_path"]
        assert staged_path.is_file()
        assert record["bytes"] == staged_path.stat().st_size
        assert record["sha256"] == hashlib.sha256(staged_path.read_bytes()).hexdigest()


def test_refuses_source_run_with_wrong_assembly_selectors(tmp_path):
    archive = _build_archive(tmp_path)
    run_manifest = archive / "run_manifest.json"
    payload = json.loads(run_manifest.read_text())
    payload["study_selectors"]["target"]["assembly_accession"] = "GCF_000001735.4"
    run_manifest.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="unexpected assembly selectors"):
        stage(archive, tmp_path / "stage")


def test_refuses_incomplete_or_failed_study_archive(tmp_path):
    archive = _build_archive(tmp_path)
    run_manifest = archive / "run_manifest.json"
    payload = json.loads(run_manifest.read_text())
    payload["status"] = "failed"
    run_manifest.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="completed, blocker-free"):
        stage(archive, tmp_path / "stage")


def test_refuses_download_provenance_with_mismatched_taxid(tmp_path):
    archive = _build_archive(tmp_path)
    download = archive / "work/data/genome/base/download_provenance.json"
    payload = json.loads(download.read_text())
    payload["taxid"] = "9999"
    download.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="taxid"):
        stage(archive, tmp_path / "stage")
