"""GFF3-aware reconstruction of spliced CDS sequences.

CDS features are emitted in transcript 5'->3' order. GFF3 phase is interpreted
from the same transcript-oriented end: the first feature's phase identifies
any leading partial codon and is removed from the reconstructed sequence;
phases on subsequent features validate the splice-junction reading frame.
Internal phase bases are retained because they can complete a codon begun in
the preceding CDS feature.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping
from urllib.parse import unquote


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
    transcript_ids: tuple[str, ...]
    line_number: int


@dataclass(frozen=True)
class CDSSequence:
    id: str
    sequence: str
    source_transcripts: tuple[str, ...]
    first_phase: int


class CDSReconstructionError(ValueError):
    """Raised when a CDS annotation cannot be reconstructed safely."""


def parse_gff3_attributes(text: str) -> dict[str, list[str]]:
    """Parse GFF3 attributes, respecting percent-escaped delimiters."""
    attributes: dict[str, list[str]] = {}
    for field in text.strip().split(";"):
        if not field:
            continue
        if "=" not in field:
            raise CDSReconstructionError(f"Malformed GFF3 attribute: {field!r}")
        key, raw_value = field.split("=", 1)
        # Split literal commas before URL-decoding, so %2C remains one ID.
        values = [unquote(value) for value in raw_value.split(",") if value]
        if values:
            attributes[key] = values
    return attributes


def read_fasta_sequences(path: str | Path) -> dict[str, str]:
    """Read FASTA into an ID-to-sequence mapping and reject duplicate IDs."""
    sequences: dict[str, list[str]] = {}
    current_id: str | None = None
    with open(path, encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:].strip()
                if not header:
                    raise CDSReconstructionError(
                        f"Empty FASTA header at {path}:{line_number}"
                    )
                sequence_id = header.split()[0]
                if sequence_id in sequences:
                    raise CDSReconstructionError(
                        f"Duplicate FASTA sequence ID {sequence_id!r} in {path}"
                    )
                sequences[sequence_id] = []
                current_id = sequence_id
            else:
                if current_id is None:
                    raise CDSReconstructionError(
                        f"Sequence text before first FASTA header at {path}:{line_number}"
                    )
                sequences[current_id].append("".join(line.split()).upper())
    return {key: "".join(parts) for key, parts in sequences.items()}


def parse_cds_features(gff_path: str | Path) -> dict[str, list[CDSFeature]]:
    """Group CDS rows by protein_id, falling back to all Parent transcript IDs.

    A row with multiple protein IDs or multiple Parent IDs is associated with
    each identifier. This preserves separate transcript records when
    protein_id is absent and supports shared CDS feature rows.
    """
    grouped: dict[str, list[CDSFeature]] = defaultdict(list)
    with open(gff_path, encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise CDSReconstructionError(
                    f"Expected 9 GFF3 columns at {gff_path}:{line_number}; "
                    f"found {len(fields)}"
                )
            if fields[2] != "CDS":
                continue

            seqid, _source, _kind, start_text, end_text, _score, strand, phase_text, attr_text = fields
            try:
                start, end = int(start_text), int(end_text)
            except ValueError as exc:
                raise CDSReconstructionError(
                    f"Non-integer CDS coordinates at {gff_path}:{line_number}"
                ) from exc
            if start < 1 or end < start:
                raise CDSReconstructionError(
                    f"Invalid 1-based inclusive CDS coordinates at {gff_path}:{line_number}"
                )
            if strand not in {"+", "-"}:
                raise CDSReconstructionError(
                    f"CDS strand must be '+' or '-' at {gff_path}:{line_number}; "
                    f"got {strand!r}"
                )
            try:
                phase = int(phase_text)
            except ValueError as exc:
                raise CDSReconstructionError(
                    f"CDS phase must be 0, 1, or 2 at {gff_path}:{line_number}; "
                    f"got {phase_text!r}"
                ) from exc
            if phase not in {0, 1, 2}:
                raise CDSReconstructionError(
                    f"CDS phase must be 0, 1, or 2 at {gff_path}:{line_number}; "
                    f"got {phase}"
                )

            attrs = parse_gff3_attributes(attr_text)
            protein_ids = attrs.get("protein_id", [])
            transcript_ids = tuple(attrs.get("Parent", []))
            identifiers = tuple(dict.fromkeys(protein_ids or transcript_ids))
            if not identifiers:
                raise CDSReconstructionError(
                    f"CDS feature has neither protein_id nor Parent at "
                    f"{gff_path}:{line_number}"
                )

            feature = CDSFeature(
                seqid, start, end, strand, phase, transcript_ids, line_number
            )
            for identifier in identifiers:
                grouped[identifier].append(feature)

    return dict(grouped)


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of DNA, preserving IUPAC ambiguity codes."""
    return sequence.translate(_COMPLEMENT)[::-1]


def reconstruct_cds_sequences(
    genome: Mapping[str, str], gff_path: str | Path
) -> list[CDSSequence]:
    """Reconstruct transcript-oriented CDS records from genome and GFF3.

    Features are ordered 5'->3' (ascending coordinates on '+', descending on
    '-'), and each negative-strand feature is reverse-complemented separately.
    The first feature's phase is removed to start at the next complete codon
    for a partial 5' CDS. Bases in later features are retained; their phase
    must agree with the cumulative coding length so split codons survive.
    Missing genome sequence IDs and inconsistent feature/phase models fail
    explicitly rather than being silently dropped.
    """
    grouped = parse_cds_features(gff_path)
    records: list[CDSSequence] = []

    for identifier in sorted(grouped):
        features = grouped[identifier]
        strands = {feature.strand for feature in features}
        seqids = {feature.seqid for feature in features}
        if len(strands) != 1 or len(seqids) != 1:
            raise CDSReconstructionError(
                f"CDS identifier {identifier!r} spans multiple sequence IDs or strands"
            )

        seqid = next(iter(seqids))
        strand = next(iter(strands))
        if seqid not in genome:
            lines = ", ".join(str(feature.line_number) for feature in features)
            raise CDSReconstructionError(
                f"GFF3 seqid {seqid!r} for CDS {identifier!r} is absent from "
                f"genome FASTA (GFF3 line(s): {lines})"
            )

        # GFF3 coordinates are 1-based inclusive. The first CDS feature is the
        # low-coordinate feature on '+', but the high-coordinate one on '-'.
        if strand == "+":
            ordered = sorted(features, key=lambda f: (f.start, f.end, f.line_number))
        else:
            ordered = sorted(features, key=lambda f: (-f.end, -f.start, f.line_number))

        first_phase = ordered[0].phase
        first_length = ordered[0].end - ordered[0].start + 1
        if first_phase > first_length:
            raise CDSReconstructionError(
                f"Initial phase {first_phase} exceeds first CDS feature length "
                f"{first_length} for {identifier!r} "
                f"(GFF3 line {ordered[0].line_number})"
            )

        fragments: list[str] = []
        total_feature_bases = 0
        for index, feature in enumerate(ordered):
            if index > 0:
                coding_bases_before = total_feature_bases - first_phase
                expected_phase = (3 - (coding_bases_before % 3)) % 3
                if feature.phase != expected_phase:
                    raise CDSReconstructionError(
                        f"Inconsistent CDS phase for {identifier!r} at GFF3 line "
                        f"{feature.line_number}: observed {feature.phase}, expected "
                        f"{expected_phase} from preceding transcript-oriented CDS length"
                    )

            fragment = genome[seqid][feature.start - 1 : feature.end].upper()
            expected_length = feature.end - feature.start + 1
            if len(fragment) != expected_length:
                raise CDSReconstructionError(
                    f"CDS coordinates {seqid}:{feature.start}-{feature.end} exceed "
                    f"the available genome sequence length {len(genome[seqid])}"
                )
            if strand == "-":
                fragment = reverse_complement(fragment)
            fragments.append(fragment)
            total_feature_bases += len(fragment)

        sequence = "".join(fragments)[first_phase:]
        if not sequence:
            raise CDSReconstructionError(
                f"CDS {identifier!r} is empty after phase handling"
            )
        transcript_ids = tuple(
            sorted({parent for feature in features for parent in feature.transcript_ids})
        )
        records.append(
            CDSSequence(identifier, sequence, transcript_ids, first_phase)
        )

    return records


def write_cds_fasta(
    records: list[CDSSequence], output_path: str | Path, width: int = 80
) -> None:
    """Write reconstructed CDS records as wrapped FASTA."""
    with open(output_path, "w", encoding="utf-8") as handle:
        for record in records:
            handle.write(f">{record.id}\n")
            for start in range(0, len(record.sequence), width):
                handle.write(record.sequence[start : start + width] + "\n")
