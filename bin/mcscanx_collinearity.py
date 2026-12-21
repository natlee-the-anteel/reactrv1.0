"""Strict parser for MCScanX .collinearity output."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable

_HEADER_RE = re.compile(r"^##\s+Alignment\s+(\d+)\s*:")
_PAIR_RE = re.compile(
    r"^\s*(\d+)\s*-\s*(\d+)\s*:\s*(\S+)\s+(\S+)\s+(\S+)\s*$"
)


def parse_collinearity_lines(lines: Iterable[str]) -> list[tuple[str, str, int]]:
    """Return (gene1, gene2, alignment_index) records in file order."""
    alignment_index: int | None = None
    records: list[tuple[str, str, int]] = []

    for line_number, raw_line in enumerate(lines, start=1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            header = _HEADER_RE.match(line)
            if header:
                alignment_index = int(header.group(1))
            continue

        pair = _PAIR_RE.match(raw_line.rstrip("\r\n"))
        if not pair:
            raise ValueError(
                f"Malformed MCScanX collinearity record at line {line_number}: "
                f"{line!r}"
            )
        if alignment_index is None:
            raise ValueError(
                f"Gene-pair record before an alignment header at line {line_number}"
            )

        _alignment_row, _gene_row, gene1, gene2, evalue = pair.groups()
        try:
            float(evalue)
        except ValueError as exc:
            raise ValueError(
                f"Invalid E-value at line {line_number}: {evalue!r}"
            ) from exc
        records.append((gene1, gene2, alignment_index))

    return records


def parse_collinearity_file(path: str | Path) -> list[tuple[str, str, int]]:
    with Path(path).open(encoding="utf-8") as handle:
        return parse_collinearity_lines(handle)
