"""Shared strand-aware reconstruction of codon-oriented CDS sequences."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping
from urllib.parse import unquote
import warnings

_COMPLEMENT = str.maketrans(
    "ACGTRYMKBDHVNacgtrymkbdhvn",
    "TGCAYRKMVHDBNtgcayrkmvhdbn",
)


@dataclass(frozen=True)
class CDSFeature:
    seqid: str
    start: int
    end: int
    strand: str
    phase: int
    attributes: Mapping[str, tuple[str, ...]]
    line_number: int


@dataclass(frozen=True)
class CDSRecord:
    identifier: str
    sequence: str
    seqid: str
    strand: str
    initial_phase: int
    phase_warnings: tuple[str, ...] = ()


def reverse_complement(sequence: str) -> str:
    """Reverse-complement DNA while retaining supported IUPAC ambiguity codes."""
    return sequence.translate(_COMPLEMENT)[::-1]


def _parse_attributes(raw: str) -> dict[str, tuple[str, ...]]:
    parsed: dict[str, tuple[str, ...]] = {}
    for item in raw.strip().split(";"):
        if not item:
            continue
        if "=" not in item:
            raise ValueError(f"Malformed GFF3 attribute without '=': {item!r}")
        key, value = item.split("=", 1)
        # Split GFF3 multi-values before decoding escaped commas.
        parsed[unquote(key)] = tuple(unquote(part) for part in value.split(","))
    return parsed


def parse_cds_features(path: str | Path) -> dict[str, list[CDSFeature]]:
    """Group CDS rows by protein_id, falling back to every Parent transcript ID."""
    grouped: dict[str, list[CDSFeature]] = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) != 9:
                raise ValueError(f"GFF3 line {line_no}: expected 9 columns, found {len(columns)}")
            if columns[2] != "CDS":
                continue

            seqid, _source, _type, raw_start, raw_end, _score, strand, raw_phase, raw_attrs = columns
            try:
                start, end = int(raw_start), int(raw_end)
            except ValueError as exc:
                raise ValueError(f"GFF3 CDS line {line_no}: invalid coordinates") from exc
            if start < 1 or end < start:
                raise ValueError(f"GFF3 CDS line {line_no}: invalid 1-based interval {start}..{end}")
            # GFF3 permits '.' (not stranded) and '?' (strand unknown).
            # Keep these syntactically valid values so reconstruction can record
            # and exclude the affected CDS instead of aborting the entire dataset.
            if strand not in {"+", "-", ".", "?"}:
                raise ValueError(
                    f"GFF3 CDS line {line_no}: invalid strand symbol {strand!r}; "
                    "expected '+', '-', '.', or '?'"
                )
            if raw_phase not in {"0", "1", "2"}:
                raise ValueError(
                    f"GFF3 CDS line {line_no}: phase must be 0, 1, or 2; got {raw_phase!r}"
                )

            attributes = _parse_attributes(raw_attrs)
            identifiers = (
                attributes.get("protein_id")
                or attributes.get("Parent")
                or attributes.get("ID")
            )
            if not identifiers:
                raise ValueError(
                    f"GFF3 CDS line {line_no}: missing protein_id, Parent, and ID attributes"
                )
            feature = CDSFeature(
                seqid, start, end, strand, int(raw_phase), attributes, line_no
            )
            for identifier in identifiers:
                if not identifier:
                    raise ValueError(f"GFF3 CDS line {line_no}: empty sequence identifier")
                grouped.setdefault(identifier, []).append(feature)
    return grouped


def _has_known_phase_exception(features: Iterable[CDSFeature]) -> bool:
    for feature in features:
        if any(
            value.lower() == "true"
            for key in ("pseudo", "pseudogene")
            for value in feature.attributes.get(key, ())
        ):
            return True
        if any(
            "ribosomal slippage" in value.lower() or "frameshift" in value.lower()
            for value in feature.attributes.get("exception", ())
        ):
            return True
    return False


def reconstruct_cds_records(
    genome: Mapping[str, str], gff3_path: str | Path,
    *, strand_conflicts: list[dict] | None = None,
    coordinate_conflicts: list[dict] | None = None,
) -> list[CDSRecord]:
    """Reconstruct CDS features in transcript 5'->3' order.

    The first feature's phase is removed once from the joined sequence, excluding
    an incomplete 5' codon. Internal feature phases are validated but not trimmed:
    their leading nucleotides can complete a codon begun in the preceding feature.
    Phase mismatches are warnings, not fatal, because NCBI documents that phase
    may be unreliable for annotations with frameshifts, gaps, or assembly errors.
    """
    records: list[CDSRecord] = []
    for identifier, features in parse_cds_features(gff3_path).items():
        seqids = {feature.seqid for feature in features}
        strands = {feature.strand for feature in features}
        if len(seqids) != 1:
            raise ValueError(
                f"CDS {identifier!r} spans multiple genomic seqids {sorted(seqids)}; "
                "trans-spliced ordering must be resolved explicitly"
            )
        unsupported_strands = sorted(
            strand for strand in strands if strand not in {"+", "-"}
        )
        inconsistent_strands = len(strands) != 1
        if unsupported_strands or inconsistent_strands:
            if strand_conflicts is None:
                if unsupported_strands:
                    raise ValueError(
                        f"CDS {identifier!r} has unsupported strand values "
                        f"{unsupported_strands}; orientation cannot be inferred"
                    )
                raise ValueError(f"CDS {identifier!r} has inconsistent strand values")
            # Do not invent a strand or emit a potentially chimeric sequence.
            reason = (
                "unsupported strand values; orientation cannot be inferred"
                if unsupported_strands
                else "inconsistent strand values"
            )
            strand_conflicts.append({
                "identifier": identifier,
                "reason": reason,
                "strands": sorted(strands),
                "unsupported_strands": unsupported_strands,
                "features": [
                    {"seqid": f.seqid, "start": f.start, "end": f.end,
                     "strand": f.strand, "line_number": f.line_number}
                    for f in features
                ],
            })
            continue
        seqid, strand = next(iter(seqids)), next(iter(strands))
        ordered = sorted(features, key=lambda item: item.start, reverse=(strand == "-"))
        if seqid not in genome:
            lines = ", ".join(str(item.line_number) for item in ordered)
            raise ValueError(
                f"CDS {identifier!r} references genome seqid {seqid!r}, absent from FASTA "
                f"(GFF3 lines {lines})"
            )

        reference = genome[seqid].upper()
        out_of_bounds = [f for f in ordered if f.end > len(reference)]
        if out_of_bounds and coordinate_conflicts is not None:
            # Exclude the entire CDS, never truncate or infer a circular wrap.
            coordinate_conflicts.append({
                "identifier": identifier,
                "reason": "coordinates exceed reference length",
                "seqid": seqid,
                "reference_length": len(reference),
                "features": [
                    {"seqid": f.seqid, "start": f.start, "end": f.end,
                     "strand": f.strand, "line_number": f.line_number}
                    for f in ordered
                ],
            })
            continue
        initial_phase = ordered[0].phase
        phase_exception = _has_known_phase_exception(ordered)
        fragments: list[str] = []
        phase_messages: list[str] = []
        cumulative_length = 0

        for index, feature in enumerate(ordered):
            if feature.end > len(reference):
                raise ValueError(
                    f"CDS {identifier!r}, GFF3 line {feature.line_number}: "
                    f"end {feature.end} exceeds {seqid!r} length {len(reference)}"
                )
            fragment = reference[feature.start - 1 : feature.end]
            if len(fragment) != feature.end - feature.start + 1:
                raise ValueError(
                    f"CDS {identifier!r}, GFF3 line {feature.line_number}: "
                    "coordinate slice has unexpected length"
                )
            if strand == "-":
                fragment = reverse_complement(fragment)
            fragments.append(fragment)

            if index and not phase_exception:
                coding_bases_before = cumulative_length - initial_phase
                expected = (3 - (coding_bases_before % 3)) % 3
                if feature.phase != expected:
                    phase_messages.append(
                        f"CDS {identifier!r}, GFF3 line {feature.line_number}: phase "
                        f"{feature.phase} disagrees with expected phase {expected}; "
                        "retaining annotated bases"
                    )
            cumulative_length += len(fragment)

        # Remove only the initial incomplete codon prefix; never trim internal exons.
        sequence = "".join(fragments)[initial_phase:]
        for message in phase_messages:
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        records.append(
            CDSRecord(
                identifier, sequence, seqid, strand, initial_phase, tuple(phase_messages)
            )
        )
    return records


def read_fasta(path: str | Path) -> dict[str, str]:
    """Read genome FASTA into memory and reject empty or duplicate identifiers."""
    records: dict[str, list[str]] = {}
    current: str | None = None
    with Path(path).open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                identifier = line[1:].split(maxsplit=1)[0]
                if not identifier:
                    raise ValueError(f"FASTA line {line_no}: empty record identifier")
                if identifier in records:
                    raise ValueError(f"FASTA contains duplicate identifier {identifier!r}")
                records[identifier] = []
                current = identifier
            elif current is None:
                raise ValueError(f"FASTA line {line_no}: sequence precedes first header")
            else:
                records[current].append(line)
    return {key: "".join(parts).upper() for key, parts in records.items()}


def write_fasta(
    records: Iterable[CDSRecord], output_path: str | Path, width: int = 80
) -> None:
    """Write stable FASTA IDs with the source 5' phase recorded in the description."""
    if width < 1:
        raise ValueError("FASTA line width must be positive")
    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(
                f">{record.identifier} cds=true initial_phase={record.initial_phase}\n"
            )
            for offset in range(0, len(record.sequence), width):
                handle.write(record.sequence[offset : offset + width] + "\n")
