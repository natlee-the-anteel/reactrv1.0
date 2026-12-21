"""Deterministic, reversible species-scoped identifiers for MCScanX inputs."""

from __future__ import annotations

import base64
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping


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


def _parse_gff_attributes(raw: str, source_path: str | Path) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for token in raw.split(";"):
        if not token:
            continue
        if "=" not in token:
            raise ValueError(f"invalid GFF3 attribute in {source_path}: {token!r}")
        key, value = token.split("=", 1)
        attrs[key] = value
    return attrs


def _parents(attrs: Mapping[str, str]) -> list[str]:
    raw = attrs.get("Parent", "")
    return [value for value in raw.split(",") if value]


def _attribute_alias(attrs: Mapping[str, str], name: str) -> str | None:
    normalized_name = name.lower().replace("_", "").replace("-", "")
    for key, value in attrs.items():
        normalized_key = key.lower().replace("_", "").replace("-", "")
        if normalized_key == normalized_name:
            return value
    return None


def _protein_ids(attrs: Mapping[str, str]) -> list[str]:
    ids: list[str] = []
    for name in ("protein_id", "proteinId", "protein_accession"):
        value = _attribute_alias(attrs, name)
        if value:
            ids.extend(part.strip() for part in value.split(",") if part.strip())
    dbxref = _attribute_alias(attrs, "Dbxref")
    if dbxref:
        for part in dbxref.split(","):
            prefix, separator, value = part.partition(":")
            if separator and prefix.lower() in {"genpept", "protein", "protein_id"}:
                ids.append(value)
    return list(dict.fromkeys(ids))


def protein_ids_from_gff_attributes(attrs: Mapping[str, str]) -> list[str]:
    """Public attribute extraction used by workflow row parsing."""
    return _protein_ids(attrs)


def gff3_hierarchy(gff_path: str | Path) -> tuple[
    dict[str, str], dict[str, str], dict[str, list[str]]
]:
    """Resolve protein -> transcript -> gene relationships from GFF3.

    Returns (protein_to_gene, protein_to_transcript, transcript_to_genes).
    NCBI-style CDS->RNA->gene paths and mRNA/CDS protein_id attributes are
    supported. Ambiguous multi-parent relationships fail instead of guessing.
    """
    path = Path(gff_path)
    features: list[tuple[str, dict[str, str]]] = []
    transcript_types = {
        "mrna", "transcript", "ncrna", "ncrna", "lncrna", "rrna", "trna",
        "snrna", "snorna", "scrna", "mirna", "pseudogenic_transcript",
    }

    for raw in path.read_text(encoding="utf-8").splitlines():
        if not raw or raw.startswith("#"):
            continue
        fields = raw.split("\t")
        if len(fields) != 9:
            raise ValueError(f"invalid GFF3 row in {path}: {raw!r}")
        attrs = _parse_gff_attributes(fields[8], path)
        feature_type = fields[2].lower()
        features.append((feature_type, attrs))

    transcript_to_genes: dict[str, list[str]] = {}
    transcript_to_proteins: dict[str, list[str]] = {}
    gene_ids = {
        attrs["ID"]
        for feature_type, attrs in features
        if feature_type == "gene" and attrs.get("ID")
    }

    for feature_type, attrs in features:
        feature_id = attrs.get("ID")
        if not feature_id:
            continue
        if feature_type in transcript_types:
            parents = _parents(attrs)
            if parents:
                transcript_to_genes[feature_id] = list(dict.fromkeys(parents))
            transcript_to_proteins[feature_id] = _protein_ids(attrs)

    protein_to_gene: dict[str, str] = {}
    protein_to_transcript: dict[str, str] = {}
    ambiguous: list[str] = []

    for feature_type, attrs in features:
        if feature_type != "cds":
            continue
        parents = _parents(attrs)
        if not parents:
            continue
        protein_ids = _protein_ids(attrs)
        for transcript_id in parents:
            inherited = transcript_to_proteins.get(transcript_id, [])
            for protein_id in list(dict.fromkeys(protein_ids + inherited)):
                genes: set[str] = set()
                if transcript_id in transcript_to_genes:
                    genes.update(transcript_to_genes[transcript_id])
                elif transcript_id in gene_ids:
                    genes.add(transcript_id)
                else:
                    # Reaching a gene without a recognized RNA feature is not
                    # enough evidence to infer a gene; report it explicitly.
                    continue
                if len(genes) != 1:
                    ambiguous.append(protein_id)
                    continue
                gene_id = next(iter(genes))
                existing_gene = protein_to_gene.get(protein_id)
                if existing_gene is not None and existing_gene != gene_id:
                    ambiguous.append(protein_id)
                    continue
                protein_to_gene[protein_id] = gene_id
                existing_transcript = protein_to_transcript.get(protein_id)
                if existing_transcript is not None and existing_transcript != transcript_id:
                    # An accession shared by multiple transcript isoforms is
                    # intentionally retained as a protein->gene mapping.
                    continue
                protein_to_transcript[protein_id] = transcript_id

    if ambiguous:
        raise ValueError(
            "ambiguous GFF3 protein-to-gene mapping for: "
            + ", ".join(sorted(set(ambiguous)))
        )
    return protein_to_gene, protein_to_transcript, transcript_to_genes


@dataclass(frozen=True)
class IsoformSelection:
    policy: str
    selected: dict[str, str]
    rows: tuple[tuple[str, str, str, str, str, int], ...]


def select_representative_isoforms(
    records: Iterable[tuple[str, str]],
    protein_to_gene: Mapping[str, str],
    policy: str = "preserve",
) -> IsoformSelection:
    """Select deterministic isoform representatives without dropping audit data.

    `preserve` keeps every protein record. `longest` keeps one protein per gene,
    with protein ID as the deterministic length tie-breaker.
    """
    normalized = policy.strip().lower()
    if not normalized:
        normalized = "preserve"
    if normalized not in {"preserve", "longest"}:
        raise ValueError(
            f"unsupported isoform policy {policy!r}; expected 'preserve' or 'longest'"
        )

    record_list = list(records)
    lengths = {protein_id: len(sequence) for protein_id, sequence in record_list}
    if len(lengths) != len(record_list):
        raise ValueError("duplicate FASTA protein identifier")

    selected: dict[str, str] = {}
    rows: list[tuple[str, str, str, str, str, int]] = []
    grouped: dict[str, list[str]] = {}
    for protein_id in lengths:
        gene_id = protein_to_gene.get(protein_id)
        if gene_id:
            grouped.setdefault(gene_id, []).append(protein_id)

    if normalized == "preserve":
        for protein_id, sequence in record_list:
            gene_id = protein_to_gene.get(protein_id, "")
            selected[protein_id] = gene_id or protein_id
            rows.append((gene_id, protein_id, protein_id, "", "kept", len(sequence)))
        return IsoformSelection(normalized, selected, tuple(rows))

    for gene_id, protein_ids in grouped.items():
        ordered = sorted(
            protein_ids,
            key=lambda protein_id: (-lengths[protein_id], protein_id),
        )
        representative = ordered[0]
        selected[representative] = gene_id
        for rank, protein_id in enumerate(ordered, start=1):
            status = "selected" if rank == 1 else "excluded"
            rows.append(
                (gene_id, protein_id, representative, str(rank), status, lengths[protein_id])
            )

    # Preserve proteins absent from the GFF mapping as separate audit records.
    mapped = {protein_id for protein_ids in grouped.values() for protein_id in protein_ids}
    for protein_id, sequence in record_list:
        if protein_id not in mapped:
            selected[protein_id] = protein_id
            rows.append(("", protein_id, protein_id, "1", "kept_unmapped", len(sequence)))
    return IsoformSelection(normalized, selected, tuple(rows))


def write_isoform_map(
    path: str | Path,
    species: str,
    selection: IsoformSelection,
    id_map: IdentifierMap,
    protein_to_transcript: Mapping[str, str] | None = None,
) -> None:
    """Write a deterministic, reversible audit table for isoform handling."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "species",
            "gene_original",
            "gene_transformed",
            "protein_original",
            "protein_transformed",
            "transcript_original",
            "transcript_transformed",
            "status",
            "policy",
            "rank",
            "sequence_length",
        ])
        for gene_id, protein_id, representative, rank, status, length in sorted(
            selection.rows,
            key=lambda row: (row[0], row[1]),
        ):
            gene_original = ""
            gene_transformed = gene_id
            if gene_id:
                try:
                    restored = id_map.restore(gene_id)
                    gene_original = restored[2]
                    gene_transformed = gene_id
                except KeyError:
                    gene_original = gene_id
                    gene_transformed = id_map.get(species, "gene", gene_id)
            try:
                protein_restored = id_map.restore(protein_id)
                protein_original = protein_restored[2]
                protein_transformed = protein_id
            except KeyError:
                protein_original = protein_id
                protein_transformed = id_map.get(species, "protein", protein_id)
            transcript_original = ""
            transcript_transformed = ""
            if protein_to_transcript:
                transcript_id = protein_to_transcript.get(protein_id)
                if transcript_id:
                    transcript_transformed = transcript_id
                    try:
                        transcript_original = id_map.restore(transcript_id)[2]
                    except KeyError:
                        transcript_original = transcript_id
                        transcript_transformed = id_map.get(
                            species, "transcript", transcript_id
                        )
            writer.writerow([
                species,
                gene_original,
                gene_transformed,
                protein_original,
                protein_transformed,
                transcript_original,
                transcript_transformed,
                status,
                selection.policy,
                rank,
                length,
            ])


def remap_gff3(
    source: str | Path,
    destination: str | Path,
    species: str,
    id_map: IdentifierMap,
) -> dict[str, str]:
    """Rewrite GFF3 seqids and feature references with reversible species IDs.

    Returns original gene ID -> transformed gene ID for downstream FASTA mapping.
    """
    source_path = Path(source)
    destination_path = Path(destination)
    destination_path.parent.mkdir(parents=True, exist_ok=True)
    lines = source_path.read_text(encoding="utf-8").splitlines()
    rows = []
    feature_ids: dict[str, str] = {}
    gene_ids: dict[str, str] = {}
    transcript_ids: dict[str, str] = {}

    for raw in lines:
        if not raw or raw.startswith("#"):
            continue
        fields = raw.split("\t")
        if len(fields) != 9:
            raise ValueError(f"invalid GFF3 row in {source_path}: {raw!r}")
        attrs = _parse_gff_attributes(fields[8], source_path)
        feature_type = fields[2].lower()
        original_id = attrs.get("ID")
        if original_id:
            if feature_type == "gene":
                transformed = id_map.add(species, "gene", original_id)
                gene_ids[original_id] = transformed
            elif feature_type in {
                "mrna", "transcript", "ncrna", "lncrna", "rrna", "trna",
                "snrna", "snorna", "scrna", "mirna", "pseudogenic_transcript",
            }:
                transformed = id_map.add(species, "transcript", original_id)
                transcript_ids[original_id] = transformed
            else:
                transformed = id_map.add(species, "feature", original_id)
            feature_ids[original_id] = transformed
        rows.append((fields, attrs))

    output_lines = []
    for fields, attrs in rows:
        fields[0] = id_map.add(species, "chromosome", fields[0])
        if "ID" in attrs:
            attrs["ID"] = feature_ids[attrs["ID"]]
        if "Parent" in attrs:
            parents = attrs["Parent"].split(",")
            attrs["Parent"] = ",".join(feature_ids.get(p, p) for p in parents)
        for key in list(attrs):
            normalized_key = key.lower().replace("_", "").replace("-", "")
            if normalized_key in {"proteinid", "proteinaccession"}:
                values = attrs[key].split(",")
                attrs[key] = ",".join(
                    id_map.add(species, "protein", value.strip())
                    for value in values
                    if value.strip()
                )
            elif normalized_key == "dbxref":
                remapped_parts = []
                for part in attrs[key].split(","):
                    prefix, separator, value = part.partition(":")
                    if separator and prefix.lower() in {
                        "genpept", "protein", "protein_id",
                    }:
                        remapped_parts.append(
                            f"{prefix}:{id_map.add(species, 'protein', value)}"
                        )
                    else:
                        remapped_parts.append(part)
                attrs[key] = ",".join(remapped_parts)
        if fields[2].lower() == "gene" and "Name" in attrs:
            attrs["Name"] = id_map.add(species, "gene", attrs["Name"])
        fields[8] = ";".join(f"{key}={value}" for key, value in attrs.items())
        output_lines.append("\t".join(fields))

    with destination_path.open("w", encoding="utf-8") as handle:
        for raw in lines:
            if raw.startswith("#"):
                handle.write(raw + "\n")
        for raw in output_lines:
            handle.write(raw + "\n")
    return gene_ids


def protein_to_gene_map(gff_path: str | Path) -> dict[str, str]:
    """Build protein ID -> gene ID mapping from GFF3 transcript/CDS relationships."""
    protein_to_gene, _, _ = gff3_hierarchy(gff_path)
    return protein_to_gene
