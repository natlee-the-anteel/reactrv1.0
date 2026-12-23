"""Offline regression tests for the pinned full-study runner and Snakemake rules."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "study" / "scripts" / "execute_full_study.py"
SPEC = importlib.util.spec_from_file_location("execute_full_study", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


def test_runner_requires_all_frozen_biological_inputs(tmp_path):
    required = MODULE.required_inputs(tmp_path)
    assert [p.relative_to(tmp_path).as_posix() for p in required] == [
        "study/manifests/datasets.yaml",
        "study/manifests/checksums.sha256",
        "study/data/processed/query_families.fasta",
        "study/data/processed/orthodb_provenance.json",
    ]
    assert all(not p.exists() for p in required)


def test_sha256_is_stable_for_identical_bytes(tmp_path):
    path = tmp_path / "frozen-input.txt"
    path.write_bytes(b"frozen biological input\\n")
    assert MODULE.sha256(path) == MODULE.sha256(path)
    assert len(MODULE.sha256(path)) == 64


def test_runner_never_claims_parameter_changes():
    import inspect
    source = inspect.getsource(MODULE.execute)
    assert '"scientific_parameters_changed": False' in source
    assert '"--dry-run"' in source
    assert '"--rerun-incomplete"' in source


def test_runner_uses_pinned_config_and_rule_conda_environments():
    import inspect
    source = inspect.getsource(MODULE.execute)
    assert 'workflow_env["REACTR_CONFIG_FILE"] = str(config.resolve())' in source
    assert '"--use-conda", "--conda-frontend", "mamba"' in source
    assert '"--conda-prefix", str(conda_prefix)' in source
    assert 'conda_prefix = root / ".snakemake" / "conda"' in source


def test_workflow_records_datasets_version_from_reactr_environment():
    workflow = (ROOT / ".github" / "workflows" / "execute-pinned-study.yml").read_text()
    assert "conda run --name reactr datasets version" in workflow
    assert "          datasets version >" not in workflow


def test_pinned_study_workflow_installs_pytest_before_execution():
    workflow = (ROOT / ".github" / "workflows" / "execute-pinned-study.yml").read_text()
    install = "conda run --name reactr python -m pip install pytest==9.2.0"
    assert install in workflow
    assert workflow.index(install) < workflow.index("study/scripts/execute_full_study.py")


def test_crispr_shell_command_avoids_snakefile_format_braces():
    rule = (ROOT / "modules" / "12_crispr.smk").read_text()
    assert "json.dumps(dict(schema_version=" in rule
    assert "json.dumps({'schema_version':" not in rule


def test_runner_exposes_repository_preset_assets_in_isolated_workdir(tmp_path):
    root = tmp_path / "repository"
    preset = root / "preset"
    preset.mkdir(parents=True)
    (preset / "pfam").mkdir()
    (preset / "pfam" / "Pfam-A.hmm").write_text("pinned database")

    work_dir = tmp_path / "run" / "work"
    work_dir.mkdir(parents=True)
    MODULE.link_external_assets(root, work_dir)

    assert (work_dir / "preset").is_symlink()
    assert (work_dir / "preset").resolve() == preset.resolve()
    assert (work_dir / "preset" / "pfam" / "Pfam-A.hmm").read_text() == "pinned database"


def test_runner_fails_clearly_when_repository_preset_assets_are_missing(tmp_path):
    root = tmp_path / "repository"
    root.mkdir()
    work_dir = tmp_path / "run" / "work"
    work_dir.mkdir(parents=True)

    try:
        MODULE.link_external_assets(root, work_dir)
    except FileNotFoundError as exc:
        assert "Required external asset directory is missing" in str(exc)
    else:
        raise AssertionError("Missing preset directory must block the full study")

def test_snakemake_failure_diagnostics_includes_rule_context_and_tail(tmp_path):
    work_dir = tmp_path / "work"
    log_dir = work_dir / ".snakemake" / "log"
    log_dir.mkdir(parents=True)
    log_path = log_dir / "20261223T000000.snakemake.log"
    log_path.write_text(
        "first line\\n"
        "Error in rule extract_selected_genes:\\n"
        "    shell command returned non-zero exit status 1\\n"
        + "\\n".join(f"tail {i}" for i in range(200))
    )

    diagnostics = MODULE.snakemake_failure_diagnostics(work_dir, max_lines=20)

    assert diagnostics is not None
    assert diagnostics["path"] == str(log_path)
    assert "Error in rule extract_selected_genes" in diagnostics["excerpt"]
    assert "tail 199" in diagnostics["excerpt"]

def test_pinned_study_saves_setup_caches_before_long_biological_execution():
    workflow = (ROOT / ".github" / "workflows" / "execute-pinned-study.yml").read_text()
    assert "uses: actions/cache/restore@v6" in workflow
    assert "uses: actions/cache/save@v6" in workflow
    assert workflow.index("Save Conda packages and environments") < workflow.index(
        "Execute the full pinned two-species study"
    )
    assert workflow.index("Save external bioinformatics assets") < workflow.index(
        "Execute the full pinned two-species study"
    )
