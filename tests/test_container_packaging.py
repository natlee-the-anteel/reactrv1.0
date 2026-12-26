"""Contract tests for reproducible container recipes and their offline profile."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
BASE_IMAGE = (
    "mambaorg/micromamba:2.10.0@sha256:"
    "e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198"
)


def test_container_recipes_pin_the_same_base_and_use_repository_dependencies():
    dockerfile = (ROOT / "containers" / "Dockerfile").read_text()
    definition = (ROOT / "containers" / "reactr.def").read_text()
    assert f"FROM {BASE_IMAGE}" in dockerfile
    assert f"From: {BASE_IMAGE}" in definition
    assert "workflow/envs/controller.yaml" in dockerfile and "dev/requirements-dev.txt" in dockerfile
    assert "workflow/envs/controller.yaml" in definition and "dev/requirements-dev.txt" in definition


def test_container_image_keeps_restricted_tools_and_external_databases_out():
    dockerfile = (ROOT / "containers" / "Dockerfile").read_text().lower()
    definition = (ROOT / "containers" / "reactr.def").read_text().lower()
    assert "deeploc" not in dockerfile + definition
    assert "pfam" not in dockerfile + definition
    assert "flashfry" not in dockerfile + definition
    assert "mcscanx" not in dockerfile + definition


def test_container_workflow_builds_and_runs_offline_validation():
    workflow = yaml.safe_load(
        (ROOT / ".github" / "workflows" / "container.yml").read_text()
    )
    job = workflow["jobs"]["container"]
    steps = job["steps"]
    assert any(step.get("uses", "").startswith("docker/build-push-action@") for step in steps)
    assert any(
        "validate_reactr.py --profile quick" in step.get("run", "")
        for step in steps
    )
    assert any("sha-${{ github.sha }}" in step.get("with", {}).get("tags", "") for step in steps)


def test_container_environment_is_aligned_with_controller_runtime():
    env = yaml.safe_load((ROOT / "workflow/envs/controller.yaml").read_text())
    deps = {str(dep).split("=")[0]: str(dep) for dep in env["dependencies"] if isinstance(dep, str)}
    assert deps["python"] == "python=3.12.10"
    assert deps["snakemake"] == "snakemake=8.25.5"


def test_published_container_keeps_primersearch_but_excludes_unused_jemboss_java_bundle():
    dockerfile = (ROOT / "containers" / "Dockerfile").read_text()
    definition = (ROOT / "containers" / "reactr.def").read_text()
    for recipe in (dockerfile, definition):
        assert "primersearch" in recipe
        assert "share/EMBOSS/jemboss" in recipe
        assert "test ! -e /opt/conda/envs/reactr/share/EMBOSS/jemboss" in recipe
        assert "rm -rf /opt/conda/envs/reactr/share/EMBOSS/jemboss" in recipe
        assert "share/EMBOSS/jemboss' -prune" in recipe
        assert "test -z" in recipe
        assert "find /opt/conda/pkgs" in recipe
