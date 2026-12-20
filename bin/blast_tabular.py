"""Validation helpers for BLAST+ outfmt 6 tabular results."""

from __future__ import annotations

from typing import Iterable, Set


def validate_blast_tabular(
    lines: Iterable[str],
    query_ids: Set[str],
    subject_ids: Set[str],
) -> int:
    """Validate BLAST outfmt 6 rows and return the number of accepted hits.

    Empty output is valid (no significant hits). Non-empty malformed rows and
    identifiers absent from the corresponding FASTA inputs are hard errors.
    """
    count = 0
    for line_number, raw_line in enumerate(lines, start=1):
        if not raw_line.strip():
            continue
        columns = raw_line.rstrip("\r\n").split("\t")
        if len(columns) != 12:
            raise ValueError(
                f"BLAST tabular line {line_number}: expected 12 outfmt-6 columns, "
                f"found {len(columns)}"
            )

        query_id, subject_id = columns[:2]
        if query_id not in query_ids:
            raise ValueError(
                f"BLAST tabular line {line_number}: unknown query ID {query_id!r}"
            )
        if subject_id not in subject_ids:
            raise ValueError(
                f"BLAST tabular line {line_number}: unknown subject ID {subject_id!r}"
            )

        try:
            for index in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11):
                float(columns[index])
        except ValueError as exc:
            raise ValueError(
                f"BLAST tabular line {line_number}: non-numeric field "
                f"in column {index + 1}"
            ) from exc
        count += 1
    return count
