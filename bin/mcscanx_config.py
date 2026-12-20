"""MCScanX parameter validation and command-line argument construction."""

from __future__ import annotations

import math
from collections.abc import Mapping


REQUIRED_PARAMETERS = ("s", "g", "m", "e")


def validate_mcscanx_config(parameters: Mapping) -> None:
    if not isinstance(parameters, Mapping):
        raise ValueError("config.yaml: 'mcscanx' must be a mapping with s, g, m, and e.")
    missing = [key for key in REQUIRED_PARAMETERS if key not in parameters]
    if missing:
        raise ValueError(
            "config.yaml: mcscanx is missing required parameter(s): "
            + ", ".join(missing)
        )

    s, g, m, e = (parameters[key] for key in REQUIRED_PARAMETERS)
    if isinstance(s, bool) or not isinstance(s, int) or s < 1:
        raise ValueError("config.yaml: mcscanx.s must be a positive integer (minimum genes per collinear block).")
    if isinstance(g, bool) or not isinstance(g, int) or g > 0:
        raise ValueError("config.yaml: mcscanx.g must be a non-positive integer gap penalty.")
    if isinstance(m, bool) or not isinstance(m, int) or m < 0:
        raise ValueError("config.yaml: mcscanx.m must be a non-negative integer maximum gap count.")
    if isinstance(e, bool) or not isinstance(e, (int, float)) or not math.isfinite(e) or not 0 < e <= 1:
        raise ValueError("config.yaml: mcscanx.e must be a finite E-value greater than 0 and at most 1.")


def mcscanx_option_args(parameters: Mapping) -> list[str]:
    validate_mcscanx_config(parameters)
    return [
        "-s", str(parameters["s"]),
        "-g", str(parameters["g"]),
        "-m", str(parameters["m"]),
        "-e", str(parameters["e"]),
    ]
