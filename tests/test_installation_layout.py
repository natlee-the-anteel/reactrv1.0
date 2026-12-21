"""Checks for controller, rule environments, and installer wiring."""

from pathlib import Path
import re

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_controller_environment_contains_only_parse_time_and_setup_dependencies() -> None:
    env = yaml.safe_load((ROOT / "environment.yaml").read_text())
    deps = env["dependencies"]
    names = {str(dep).split("=")[0] for dep in deps if isinstance(dep, str)}
    assert env["name"] == "reactr"
    assert {"snakemake", "mamba", "python", "biopython", "pandas", "hmmer"} <= names
    assert "blast" not in names
    assert "diamond" not in names


def test_rule_environment_specs_are_pinned_and_cover_runtime_tools() -> None:
    env_dir = ROOT / "workflow" / "envs"
    expected = {"sequence.yaml", "annotation.yaml", "phylogeny.yaml", "crispr.yaml"}
    assert expected <= {path.name for path in env_dir.glob("*.yaml")}
    parsed = {path.stem: yaml.safe_load(path.read_text()) for path in env_dir.glob("*.yaml")}
    for env in parsed.values():
        assert env["dependencies"]
        for dep in env["dependencies"]:
            if isinstance(dep, str):
                assert "=" in dep or dep == "pip"
            else:
                assert "pip" in dep
                assert all("==" in item for item in dep["pip"])
    seq = {str(dep).split("=")[0] for dep in parsed["sequence"]["dependencies"] if isinstance(dep, str)}
    ann = {str(dep).split("=")[0] for dep in parsed["annotation"]["dependencies"] if isinstance(dep, str)}
    phy = {str(dep).split("=")[0] for dep in parsed["phylogeny"]["dependencies"] if isinstance(dep, str)}
    crispr = {str(dep).split("=")[0] for dep in parsed["crispr"]["dependencies"] if isinstance(dep, str)}
    assert {"biopython", "blast", "hmmer", "diamond", "samtools", "ncbi-datasets-cli"} <= seq
    assert {"biopython", "gffutils", "gmap", "emboss", "primer3", "meme"} <= ann
    assert {"biopython", "muscle", "iqtree", "pal2nal", "kakscalculator2"} <= phy
    assert {"openjdk", "blast", "primer3", "emboss"} <= crispr


def test_pipeline_rule_groups_are_connected_to_conda_environments() -> None:
    groups = {
        "modules/02_query_filtering.smk": "sequence",
        "modules/04_hmmer.smk": "sequence",
        "modules/05_alignment_phylo.smk": "phylogeny",
        "modules/06_domain_analysis.smk": "annotation",
        "modules/07_annotation.smk": "annotation",
        "modules/08_gmap.smk": "annotation",
        "modules/09_primers.smk": "annotation",
        "modules/10_conservation.smk": "phylogeny",
        "modules/11_visualization.smk": "annotation",
        "modules/12_crispr.smk": "crispr",
        "LoadDatasets_modules/01_download.smk": "sequence",
        "LoadDatasets_modules/02_gff_processing.smk": "sequence",
        "LoadDatasets_modules/03_annotation_db.smk": "sequence",
        "LoadDatasets_modules/04_cds_extraction.smk": "sequence",
        "LoadDatasets_modules/05_proteome_prep.smk": "sequence",
        "LoadDatasets_modules/06_alignment.smk": "sequence",
    }
    for relative_path, env_name in groups.items():
        source = (ROOT / relative_path).read_text()
        assert re.search(rf'^\\s+conda:\\s+"\\.\\./workflow/envs/{env_name}\\.yaml"', source, re.MULTILINE)
    indexing = (ROOT / "LoadDatasets_modules/08_indexing.smk").read_text()
    assert '../workflow/envs/annotation.yaml' in indexing
    assert '../workflow/envs/crispr.yaml' in indexing


def test_installer_bootstraps_conda_and_creates_rule_envs() -> None:
    script = (ROOT / "setup.sh").read_text()
    assert "Miniforge3-" in script
    assert '"$CONDA_EXE" env update' in script
    assert 'PFAM_VERSION="39.0"' in script
    assert "md5_checksums" in script
    assert 'MC_COMMIT="80282092163088f1315e5bc9d45707771f30287d"' in script
    assert "FlashFry/releases/download/1.15/" in script
    assert "--conda-create-envs-only" in script
    assert '>> "$HOME/.bashrc"' not in script
    assert '>> "$HOME/.zshrc"' not in script
