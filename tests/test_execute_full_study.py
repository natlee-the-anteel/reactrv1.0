"""Offline tests for the full-study runner's fail-closed prerequisite gate."""
import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "study" / "scripts" / "execute_full_study.py"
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
    path.write_bytes(b"frozen biological input\n")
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


def test_workflow_records_datasets_version_from_reactr_environment():
    workflow = (Path(__file__).parents[1] / ".github" / "workflows" / "execute-pinned-study.yml").read_text()
    assert "conda run --name reactr datasets version" in workflow
    assert "          datasets version >" not in workflow

    
def test_pinned_study_workflow_installs_pytest_before_quick_validation():
    workflow = (Path(__file__).parents[1] / ".github" / "workflows" / "execute-pinned-study.yml").read_text()
    install = "conda run --name reactr python -m pip install pytest==9.2.0"
    assert install in workflow
    assert workflow.index(install) < workflow.index("study/scripts/execute_full_study.py")
