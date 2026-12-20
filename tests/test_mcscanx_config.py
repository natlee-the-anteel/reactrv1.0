import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import pytest

from mcscanx_config import mcscanx_option_args, validate_mcscanx_config


DEFAULTS = {"s": 5, "g": -1, "m": 25, "e": 1e-5}


def test_upstream_v1_defaults_are_valid_and_build_expected_arguments():
    validate_mcscanx_config(DEFAULTS)
    assert mcscanx_option_args(DEFAULTS) == [
        "-s", "5", "-g", "-1", "-m", "25", "-e", "1e-05"
    ]


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("s", 0, "positive integer"),
        ("s", True, "positive integer"),
        ("g", "negative", "non-positive integer gap penalty"),
        ("g", 1, "non-positive integer gap penalty"),
        ("m", -1, "non-negative integer"),
        ("e", 0, "E-value"),
        ("e", 1.1, "E-value"),
        ("e", float("nan"), "E-value"),
    ],
)
def test_invalid_mcscanx_parameters_fail_with_actionable_messages(key, value, message):
    parameters = dict(DEFAULTS)
    parameters[key] = value
    with pytest.raises(ValueError, match=message):
        validate_mcscanx_config(parameters)


def test_missing_mcscanx_parameter_is_reported():
    with pytest.raises(ValueError, match="missing required"):
        validate_mcscanx_config({"s": 5, "g": -1, "m": 25})
