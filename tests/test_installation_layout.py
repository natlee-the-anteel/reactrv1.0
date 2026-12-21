"""Checks for the installation environment layout."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_controller_environment_is_small_and_pinned() -> None:
    env = yaml.safe_load((ROOT / "environment.yaml").read_text())
    deps = env["dependencies"]
    assert env["name"] == "reactr"
    assert any(str(dep).startswith("snakemake=") for dep in deps)
    assert not any(str(dep).startswith(("blast", "hmmer", "meme", "samtools")) for dep in deps)


def test_rule_environment_specs_are_pinned() -> None:
    env_dir = ROOT / "workflow" / "envs"
    expected = {"sequence.yaml", "annotation.yaml", "phylogeny.yaml", "crispr.yaml"}
    assert expected <= {path.name for path in env_dir.glob("*.yaml")}
    for path in env_dir.glob("*.yaml"):
        env = yaml.safe_load(path.read_text())
        assert env["dependencies"]
        assert all(isinstance(dep, str) and "=" in dep for dep in env["dependencies"])


def test_installer_does_not_edit_shell_startup_files() -> None:
    script = (ROOT / "setup.sh").read_text()
    assert ".bashrc" not in script
    assert ".zshrc" not in script
    assert "conda env update" in script
