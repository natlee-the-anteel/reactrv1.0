"""Deterministic, reversible species-scoped identifiers for MCScanX inputs."""

from __future__ import annotations

import base64
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


def species_namespace(species: str) -> str:
    """Injectively encode a manifest species key into a filesystem-safe token."""
    if not species or not species.strip():
        raise ValueError("species identifier must be a non-empty string")
    encoded = base64.urlsafe_b64encode(species.encode("utf-8")).decode("ascii").rstrip("=")
    return "sp" + encoded


def mapped_id(species: str, kind: str, original: str) -> str:
    if kind not in {"chromosome", "gene", "transcript", "protein", "feature"}:
        raise ValueError(f"unsupported identifier kind: {kind}")
    if not original:
        raise ValueError("original identifier must not be empty")
    return f"{species_namespace(species)}__{kind}__{original}"


@dataclass(frozen=True)
class MappingRow:
    species: str
    sequence_type: str
    original_id: str
    transformed_id: str


class IdentifierMap:
    def __init__(self) -> None:
        self._forward: dict[tuple[str, str, str], str] = {}
        self._reverse: dict[str, MappingRow] = {}

    def add(self, species: str, sequence_type: str, original_id: str) -> str:
        key = (species, sequence_type, original_id)
        transformed = mapped_id(species, sequence_type, original_id)
        existing = self._reverse.get(transformed)
        row = MappingRow(species, sequence_type, original_id, transformed)
        if existing is not None and existing != row:
            raise ValueError(f"identifier collision for {transformed!r}")
        self._forward[key] = transformed
        self._reverse[transformed] = row
        return transformed

    def get(self, species: str, sequence_type: str, original_id: str) -> str:
        return self._forward.get(
            (species, sequence_type, original_id),
            mapped_id(species, sequence_type, original_id),
        )

    def restore(self, transformed_id: str) -> tuple[str, str, str]:
        try:
            row = self._reverse[transformed_id]
        except KeyError as exc:
            raise KeyError(f"unknown transformed identifier: {transformed_id}") from exc
        return row.species, row.sequence_type, row.original_id

    def write(self, path: str | Path) -> None:
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["species", "sequence_type", "original_id", "transformed_id"])
            for row in sorted(
                self._reverse.values(),
                key=lambda item: (item.species, item.sequence_type, item.original_id),
            ):
                writer.writerow(
                    [row.species, row.sequence_type, row.original_id, row.transformed_id]
                )

    @classmethod
    def read(cls, path: str | Path) -> "IdentifierMap":
        result = cls()
        with Path(path).open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"species", "sequence_type", "original_id", "transformed_id"}
            if set(reader.fieldnames or []) != required:
                raise ValueError("invalid identifier map header")
            for row in reader:
                transformed = result.add(
                    row["species"], row["sequence_type"], row["original_id"]
                )
                if transformed != row["transformed_id"]:
                    raise ValueError("identifier map contains a non-canonical transformed ID")
        return result


def remap_fasta_headers(
    records: Iterable[tuple[str, str]], species: str, id_map: IdentifierMap
) -> list[tuple[str, str]]:
    """Prefix FASTA IDs while preserving sequence text and record order."""
    remapped = []
    seen = set()
    for original_id, sequence in records:
        if original_id in seen:
            raise ValueError(f"duplicate FASTA identifier in {species}: {original_id}")
        seen.add(original_id)
        remapped.append((id_map.add(species, "protein", original_id), sequence))
    return remapped
