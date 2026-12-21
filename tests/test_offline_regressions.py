"""Cross-cutting offline regression checks for the CI contract."""

from pathlib import Path
import sys

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from config_validation import validate_user_config


def test_checked_in_config_passes_early_validation():
    config = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))
    validate_user_config(config)


def test_offline_snakemake_fixture_is_self_contained():
    fixture = ROOT / "tests" / "fixtures" / "offline"
    workflow = (fixture / "Snakefile").read_text(encoding="utf-8")
    data = (fixture / "sequences.tsv").read_text(encoding="utf-8")

    assert "rule summarize_fixture" in workflow
    assert "https://" not in workflow
    assert "NCBI" not in workflow
    assert len(data.splitlines()) == 2
    assert all(line.startswith("synthetic_") for line in data.splitlines())
