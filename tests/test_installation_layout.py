"""Checks for the current REACTR runtime and staged rule environments."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_runtime_environment_has_parser_imports_and_rule_tools() -> None:
    env = yaml.safe_load((ROOT / "environment.yaml").read_text())
    deps = env["dependencies"]
    names = {str(dep).split("=")[0] for dep in deps if isinstance(dep, str)}
    assert env["name"] == "reactr"
    assert {"snakemake", "mamba", "python", "biopython", "pandas"} <= names
    assert {
        "blast", "hmmer", "diamond", "muscle", "iqtree", "meme",
        "gmap", "samtools", "emboss", "primer3", "openjdk",
    } <= names
    pip_block = next(dep["pip"] for dep in deps if isinstance(dep, dict) and "pip" in dep)
    assert "pygenomeviz==1.6.1" in pip_block
    assert "dna-features-viewer==3.1.5" in pip_block


def test_rule_environment_specs_are_pinned() -> None:
    env_dir = ROOT / "workflow" / "envs"
    expected = {"sequence.yaml", "annotation.yaml", "phylogeny.yaml", "crispr.yaml"}
    assert expected <= {path.name for path in env_dir.glob("*.yaml")}
    for path in env_dir.glob("*.yaml"):
        env = yaml.safe_load(path.read_text())
        assert env["dependencies"]
        assert all(isinstance(dep, str) and "=" in dep for dep in env["dependencies"])


def test_installer_bootstraps_conda_and_verifies_external_assets() -> None:
    script = (ROOT / "setup.sh").read_text()
    assert "Miniforge3-" in script
    assert '"$CONDA_EXE" env update' in script
    assert "Pfam_VERSION" not in script
    assert 'PFAM_VERSION="39.0"' in script
    assert 'md5_checksums' in script
    assert 'MC_COMMIT="80282092163088f1315e5bc9d45707771f30287d"' in script
    assert "FlashFry/releases/download/1.15/" in script
    assert '> "$HOME/.bashrc"' not in script
    assert '> "$HOME/.zshrc"' not in script
