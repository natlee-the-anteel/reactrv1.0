"""Fast repository-structure smoke tests; these do not validate biology."""

from pathlib import Path

import pytest


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]

CORE_FILES = (
    "README.md",
    "Snakefile",
    "config.yaml",
    "workflow/envs/controller.yaml",
    "dev/requirements-dev.txt",
    "scripts/setup.sh",
    "scripts/MainPipeline.smk",
    "scripts/LoadDatasets.smk",
    "modules/00_init.smk",
    "LoadDatasets_modules/00_init_data.smk",
)


@pytest.mark.parametrize("relative_path", CORE_FILES)
def test_core_workflow_files_exist(relative_path: str) -> None:
    """Catch accidental removal or relocation of the current public entry points."""
    assert (REPOSITORY_ROOT / relative_path).is_file(), (
        f"Expected REACTR workflow file is missing: {relative_path}"
    )


def test_test_fixture_guidance_exists() -> None:
    """Keep fixture conventions discoverable to future contributors."""
    assert (REPOSITORY_ROOT / "tests" / "README.md").is_file()


def test_repository_layout_keeps_only_documented_root_manifests() -> None:
    """Runtime/development manifests and installer logic have canonical homes."""
    assert not (REPOSITORY_ROOT / "environment.yaml").exists()
    assert not (REPOSITORY_ROOT / "requirements-dev.txt").exists()
    assert (REPOSITORY_ROOT / "setup.sh").is_file()
    assert (REPOSITORY_ROOT / "scripts" / "setup.sh").is_file()
    assert (REPOSITORY_ROOT / "docs" / "repository_layout.md").is_file()
