#!/usr/bin/env python3
"""Freeze OrthoDB v11 Viridiplantae groups and map them to pinned NCBI proteins.

Only exact OrthoDB member IDs and exact normalized amino-acid sequence matches
are accepted. The original API responses are cached under the ignored raw-data
directory so an interrupted run can resume without changing the source data.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import socket
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

API = "https://data.orthodb.org/v11"
LEVEL = 33090
ARABIDOPSIS = 3702
RICE = 39947
STUDY_TAXA = (ARABIDOPSIS, RICE)
USER_AGENT = "REACTR-study/1.0 (reproducible research)"
AA = re.compile(r"^[ABCDEFGHIKLMNPQRSTVWXYZJUO*]+$", re.I)
RETRYABLE_HTTP = {408, 425, 429, 500, 502, 503, 504}


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def display_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        return str(resolved)


def write_text_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)


def save_raw(path: Path, raw: bytes) -> dict[str, Any]:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_bytes(raw)
    os.replace(temporary, path)
    return {
        "path": display_path(path),
        "bytes": len(raw),
        "sha256": sha256_bytes(raw),
    }


def retry_after_seconds(error: HTTPError, attempt: int) -> float:
    value = error.headers.get("Retry-After") if error.headers else None
    if value:
        try:
            return max(0.0, float(value))
        except ValueError:
            try:
                target = parsedate_to_datetime(value)
                return max(0.0, (target - datetime.now(timezone.utc)).total_seconds())
            except (TypeError, ValueError, OverflowError):
                pass
    return min(60.0, float(2 ** attempt))


def request_bytes(
    url: str,
    timeout: int = 90,
    attempts: int = 6,
    sleep_fn=time.sleep,
) -> bytes:
    """GET with bounded retries for rate limits, transient server and network errors."""
    request = Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json,text/plain,*/*"})
    for attempt in range(attempts):
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in RETRYABLE_HTTP or attempt + 1 >= attempts:
                raise RuntimeError(
                    f"OrthoDB request failed after {attempt + 1} attempt(s): {url}: "
                    f"HTTP {exc.code} {exc.reason}"
                ) from exc
            sleep_fn(retry_after_seconds(exc, attempt))
        except (URLError, TimeoutError, socket.timeout) as exc:
            if attempt + 1 >= attempts:
                raise RuntimeError(
                    f"OrthoDB request failed after {attempts} attempts: {url}: {exc}"
                ) from exc
            sleep_fn(min(60.0, float(2 ** attempt)))
    raise RuntimeError(f"OrthoDB request failed without a response: {url}")


def data_items(payload: dict[str, Any]) -> list[Any]:
    data = payload.get("data")
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        # Some API versions serialize an ID-keyed object rather than a list.
        return list(data.items())
    raise ValueError("Unexpected OrthoDB /search data payload; expected a list or object")


def group_id(item: Any) -> str:
    if isinstance(item, str):
        result = item
    elif isinstance(item, dict):
        result = next(
            (str(item[key]) for key in ("id", "group", "cluster_id", "og_id") if item.get(key)),
            "",
        )
    elif isinstance(item, (tuple, list)) and item:
        result = str(item[0])
    else:
        result = ""
    result = result.strip()
    if not result:
        raise ValueError(f"Cannot extract an OrthoDB group ID from search item: {item!r}")
    if not re.fullmatch(r"[A-Za-z0-9._-]+", result):
        raise ValueError(f"OrthoDB returned an unsafe group ID: {result!r}")
    return result


def taxon_members(payload: dict[str, Any]) -> dict[int, list[str]]:
    """Parse live OrthoDB v11 organism records into taxid -> stable gene IDs.

    Each data item contains organism.id (for example, 3702_0) and a genes list.
    The OrthoDB member identifier is gene_id.param (for example,
    3702_0:003d67); gene_id.id is often a public locus identifier and is not
    the stable OrthoDB member key.
    """
    data = payload.get("data")
    if not isinstance(data, list):
        raise ValueError("Unexpected OrthoDB v11 /orthologs data; expected an array of organism records")
    result: dict[int, list[str]] = {}
    for index, organism_record in enumerate(data):
        if not isinstance(organism_record, dict):
            raise ValueError(f"Malformed /orthologs organism record at index {index}")
        organism = organism_record.get("organism")
        if not isinstance(organism, dict):
            raise ValueError(f"Missing organism metadata in /orthologs record {index}")
        organism_id = str(organism.get("id", "")).strip()
        match = re.fullmatch(r"(\d+)_\d+", organism_id)
        if not match:
            raise ValueError(f"Invalid OrthoDB organism ID in /orthologs record {index}: {organism_id!r}")
        taxid = int(match.group(1))
        genes = organism_record.get("genes")
        if not isinstance(genes, list):
            raise ValueError(f"Missing gene list for OrthoDB organism {organism_id}")
        member_ids: list[str] = []
        for gene_index, gene in enumerate(genes):
            if not isinstance(gene, dict):
                raise ValueError(f"Malformed gene record for {organism_id} at index {gene_index}")
            gene_id = gene.get("gene_id")
            if not isinstance(gene_id, dict):
                raise ValueError(f"Missing gene_id object for {organism_id} at index {gene_index}")
            member_id = str(gene_id.get("param", "")).strip()
            expected_prefix = organism_id + ":"
            if not member_id.startswith(expected_prefix):
                raise ValueError(f"OrthoDB member ID {member_id!r} does not match organism {organism_id!r}")
            member_ids.append(member_id)
        if taxid in result:
            raise ValueError(f"Duplicate organism record for OrthoDB taxid {taxid}")
        result[taxid] = member_ids
    if not result:
        raise ValueError("OrthoDB v11 /orthologs response contained no organism records")
    return result


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header, chunks = line[1:].strip(), []
        elif header is None:
            raise ValueError("FASTA sequence occurs before its first header")
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if not records:
        raise ValueError("OrthoDB returned no FASTA records")
    for header, sequence in records:
        if not sequence or not AA.fullmatch(sequence) or "*" in sequence[:-1]:
            raise ValueError(f"Invalid amino-acid FASTA sequence for {header!r}")
    return records


def fasta_member_id(header: str) -> str:
    token = header.split()[0] if header.split() else ""
    if not token:
        raise ValueError("Empty FASTA header")
    return token


def fasta_taxid(member_id: str) -> int | None:
    match = re.match(r"^(?P<taxid>\d+)_", member_id)
    return int(match.group("taxid")) if match else None


def is_complete_sequence(sequence: str, header: str) -> bool:
    """Conservative representative filter; ambiguous X and terminal stop are incomplete."""
    return "X" not in sequence and "*" not in sequence and "partial" not in header.lower()


def fasta_accession(header: str) -> str:
    token = header.split()[0]
    if "|" in token:
        fields = token.split("|")
        if len(fields) >= 2 and fields[1]:
            return fields[1]
    return token


def read_fasta(path: Path) -> list[tuple[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Protein FASTA is missing or empty: {path}")
    return parse_fasta(path.read_text(encoding="utf-8"))


def load_proteome(path: Path) -> dict[str, list[tuple[str, str]]]:
    """Index exact protein sequence hashes to all matching NCBI accessions."""
    by_hash: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for header, sequence in read_fasta(path):
        accession = fasta_accession(header)
        if not accession:
            raise ValueError(f"Cannot extract a protein accession from FASTA header {header!r}")
        by_hash[sha256_bytes(sequence.encode("ascii"))].append((accession, sequence))
    return dict(by_hash)


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def fetch_raw(
    endpoint: str,
    params: dict[str, Any],
    path: Path,
    min_interval: float,
    sleep_fn=time.sleep,
) -> tuple[dict[str, Any] | None, bytes, dict[str, Any]]:
    """Fetch/cache one version-pinned endpoint response and preserve its provenance."""
    url = f"{API}/{endpoint}?{urlencode(params)}"
    cached = path.is_file() and path.stat().st_size > 0
    if cached:
        raw = path.read_bytes()
        retrieved_at = None
    else:
        retrieved_at = datetime.now(timezone.utc).isoformat()
        raw = request_bytes(url)
        if endpoint == "fasta":
            try:
                parse_fasta(raw.decode("utf-8"))
            except UnicodeDecodeError as exc:
                raise ValueError(f"OrthoDB returned non-UTF-8 FASTA: {url}") from exc
        else:
            try:
                payload_check = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise ValueError(f"OrthoDB returned invalid JSON: {url}") from exc
            if not isinstance(payload_check, dict):
                raise ValueError(f"OrthoDB returned a non-object JSON response: {url}")
            if payload_check.get("status") == "error" or "data" not in payload_check:
                raise RuntimeError(f"OrthoDB API error or missing data for {url}: {payload_check}")
        save_raw(path, raw)
        # The v11 user guide rate-limits /fasta and /tab to one request per second.
        if endpoint == "fasta" and min_interval > 0:
            sleep_fn(min_interval)

    payload: dict[str, Any] | None = None
    if endpoint == "fasta":
        try:
            parse_fasta(raw.decode("utf-8"))
        except UnicodeDecodeError as exc:
            raise ValueError(f"Cached OrthoDB FASTA is not UTF-8: {path}") from exc
    else:
        try:
            payload = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise ValueError(f"Cached OrthoDB JSON is invalid: {path}") from exc
        if not isinstance(payload, dict) or payload.get("status") == "error" or "data" not in payload:
            raise ValueError(f"Cached OrthoDB response is not a valid data response: {path}")

    metadata = {
        "path": display_path(path),
        "bytes": len(raw),
        "sha256": sha256_bytes(raw),
        "url": url,
        "endpoint": endpoint,
        "parameters": params,
        "cached_from_previous_run": cached,
        "retrieved_at_utc": retrieved_at,
    }
    return payload, raw, metadata


def _mapping_row(
    group: str,
    member_id: str,
    taxid: int | str,
    status: str,
    reason: str,
    fasta_header: str = "",
    digest: str = "",
    accession: str = "",
    expected_occurrences: int = 1,
) -> dict[str, Any]:
    return {
        "group_id": group,
        "orthodb_gene_id": member_id,
        "taxid": taxid,
        "ncbi_protein_accession": accession,
        "sequence_sha256": digest,
        "mapping_status": status,
        "reason": reason,
        "fasta_header": fasta_header,
        "expected_member_occurrences": expected_occurrences,
    }


def map_group_members(
    gid: str,
    members_by_taxid: dict[int, list[str]],
    fasta_records: list[tuple[str, str]],
    arab_proteins: dict[str, list[tuple[str, str]]],
    rice_proteins: dict[str, list[tuple[str, str]]],
) -> tuple[list[dict[str, Any]], dict[int, list[dict[str, Any]]], dict[str, int]]:
    """Map only members explicitly listed by /orthologs; preserve FASTA anomalies."""
    rows: list[dict[str, Any]] = []
    mapped: dict[int, list[dict[str, Any]]] = {ARABIDOPSIS: [], RICE: []}
    expected = {
        taxid: [str(value).strip() for value in members_by_taxid.get(taxid, [])]
        for taxid in STUDY_TAXA
    }
    expected_counts = {taxid: Counter(ids) for taxid, ids in expected.items()}
    expected_sets = {taxid: set(ids) for taxid, ids in expected.items()}
    by_id: dict[tuple[int, str], list[tuple[str, str]]] = defaultdict(list)
    extra_records: list[tuple[str, str, int | None, str]] = []

    for header, sequence in fasta_records:
        member_id = fasta_member_id(header)
        taxid = fasta_taxid(member_id)
        if taxid not in STUDY_TAXA or member_id not in expected_sets[taxid]:
            extra_records.append((member_id, sequence, taxid, header))
        else:
            by_id[(taxid, member_id)].append((header, sequence))

    for taxid in STUDY_TAXA:
        proteome = arab_proteins if taxid == ARABIDOPSIS else rice_proteins
        for member_id, occurrences in sorted(expected_counts[taxid].items()):
            fasta_matches = by_id.get((taxid, member_id), [])
            if occurrences > 1:
                for _ in range(occurrences):
                    rows.append(_mapping_row(
                        gid, member_id, taxid, "duplicate_member_in_orthologs_response",
                        "The /orthologs response lists this member ID more than once.",
                        expected_occurrences=occurrences,
                    ))
                if len(fasta_matches) > 1:
                    for header, sequence in fasta_matches:
                        rows.append(_mapping_row(
                            gid, member_id, taxid, "duplicate_member_in_orthodb_fasta",
                            "The /fasta response also contains this duplicated member ID; all copies excluded.",
                            fasta_header=header,
                            digest=sha256_bytes(sequence.encode("ascii")),
                            expected_occurrences=occurrences,
                        ))
                elif not fasta_matches:
                    rows.append(_mapping_row(
                        gid, member_id, taxid, "missing_from_orthodb_fasta",
                        "Duplicated /orthologs member ID is absent from /fasta.",
                        expected_occurrences=occurrences,
                    ))
                continue
            if not fasta_matches:
                rows.append(_mapping_row(
                    gid, member_id, taxid, "missing_from_orthodb_fasta",
                    "Member is listed by /orthologs but absent from /fasta.",
                ))
                continue
            if len(fasta_matches) > 1:
                for header, sequence in fasta_matches:
                    rows.append(_mapping_row(
                        gid, member_id, taxid, "duplicate_member_in_orthodb_fasta",
                        "The /fasta response contains this member ID more than once; all copies excluded.",
                        fasta_header=header,
                        digest=sha256_bytes(sequence.encode("ascii")),
                    ))
                continue

            header, sequence = fasta_matches[0]
            digest = sha256_bytes(sequence.encode("ascii"))
            matches = [
                (accession, reference_sequence)
                for accession, reference_sequence in proteome.get(digest, [])
                if reference_sequence == sequence
            ]
            complete = is_complete_sequence(sequence, header)
            if len(matches) > 1:
                status = "ambiguous_sequence_match"
                accession = ""
                reason = f"Exact sequence matches {len(matches)} NCBI protein records."
            elif len(matches) == 0:
                status = "unmatched"
                accession = ""
                reason = "No exact amino-acid sequence match in the frozen NCBI proteome."
            elif not complete:
                status = "incomplete_sequence"
                accession = ""
                reason = "Exact sequence match exists, but sequence/header is incomplete or ambiguous."
            else:
                status = "complete_unique_sequence_match"
                accession = matches[0][0]
                reason = ""
                mapped[taxid].append({
                    "header": header,
                    "sequence": sequence,
                    "digest": digest,
                    "status": status,
                    "accession": accession,
                })
            rows.append(_mapping_row(
                gid, member_id, taxid, status, reason,
                fasta_header=header,
                digest=digest,
                accession=accession,
            ))

    for member_id, sequence, taxid, header in extra_records:
        if taxid is None:
            status = "unrecognized_orthodb_fasta_header"
            reason = "FASTA header does not begin with an OrthoDB taxon-prefixed gene ID."
        elif member_id not in expected_sets.get(taxid, set()):
            status = "fasta_member_not_listed_by_orthologs"
            reason = "The /fasta response contains a member not listed by /orthologs."
        else:
            # Defensive branch; recognized expected taxa are processed above.
            status = "unexpected_fasta_record"
            reason = "FASTA record could not be reconciled with the expected member set."
        rows.append(_mapping_row(
            gid, member_id, taxid if taxid is not None else "",
            status, reason, fasta_header=header,
            digest=sha256_bytes(sequence.encode("ascii")),
        ))

    status_counts = Counter(row["mapping_status"] for row in rows)
    counts = {
        "fasta_record_count": len(fasta_records),
        "expected_member_count": sum(len(ids) for ids in expected.values()),
        "complete_unique_arabidopsis": len(mapped[ARABIDOPSIS]),
        "complete_unique_rice": len(mapped[RICE]),
        "missing_from_orthodb_fasta": status_counts["missing_from_orthodb_fasta"],
        "duplicate_member_in_orthologs_response": status_counts["duplicate_member_in_orthologs_response"],
        "duplicate_member_in_orthodb_fasta": status_counts["duplicate_member_in_orthodb_fasta"],
        "fasta_member_not_listed_by_orthologs": status_counts["fasta_member_not_listed_by_orthologs"],
        "unmatched": status_counts["unmatched"],
        "ambiguous_sequence_match": status_counts["ambiguous_sequence_match"],
        "incomplete_sequence": status_counts["incomplete_sequence"],
    }
    return rows, mapped, counts


def run(args: argparse.Namespace) -> dict[str, Any]:
    raw_dir = args.raw_dir
    out = args.output_dir
    raw_dir.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    arab_path = args.arabidopsis_proteins.resolve()
    rice_path = args.rice_proteins.resolve()
    arab_proteins = load_proteome(arab_path)
    rice_proteins = load_proteome(rice_path)

    provenance: dict[str, Any] = {
        "schema_version": "1.1.0",
        "source": "OrthoDB",
        "release": "v11.0",
        "api_base": API,
        "level_taxid": LEVEL,
        "species_taxids": [ARABIDOPSIS, RICE],
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_proteomes": {
            "arabidopsis": {"path": display_path(arab_path), "bytes": arab_path.stat().st_size, "sha256": sha256_file(arab_path)},
            "rice": {"path": display_path(rice_path), "bytes": rice_path.stat().st_size, "sha256": sha256_file(rice_path)},
        },
        "pagination": {
            "endpoint": "/search",
            "page_size": args.page_size,
            "pages": [],
            "total_groups_reported_by_api": None,
        },
        "requests": [],
        "selection_rule": (
            "Select lexicographically smallest group IDs with at least one complete, "
            "uniquely exact-sequence-mapped member from each study species; maximum requested groups."
        ),
        "mapping_rule": (
            "Only /orthologs-listed member IDs are eligible. Require exact normalized amino-acid "
            "sequence SHA-256 and sequence equality against the accession-pinned NCBI proteome. "
            "Retain duplicate, missing, extra, ambiguous, incomplete and unmatched records as exceptions."
        ),
        "raw_archive_policy": (
            "Raw v11 API responses are cached under the ignored raw directory. "
            "The provenance index records their exact request URLs, parameters, sizes and SHA-256 values."
        ),
    }

    groups: set[str] = set()
    skip = 0
    page = 0
    while True:
        params = {
            "level": LEVEL,
            "species": f"{ARABIDOPSIS},{RICE}",
            "skip": skip,
            "take": args.page_size,
        }
        path = raw_dir / "search" / f"page_{page:05d}.json"
        payload, _, meta = fetch_raw("search", params, path, 0)
        assert payload is not None
        items = data_items(payload)
        for item in items:
            groups.add(group_id(item))
        count = payload.get("count")
        if count is not None:
            try:
                provenance["pagination"]["total_groups_reported_by_api"] = int(count)
            except (TypeError, ValueError):
                raise ValueError(f"Invalid OrthoDB /search count value: {count!r}")
        provenance["pagination"]["pages"].append({
            **meta,
            "skip": skip,
            "returned": len(items),
        })
        next_skip = skip + len(items)
        total = provenance["pagination"]["total_groups_reported_by_api"]
        if total is not None:
            if next_skip >= total:
                break
            if not items:
                raise RuntimeError(
                    f"OrthoDB pagination stopped early: skip={skip}, reported count={total}"
                )
        elif len(items) < args.page_size:
            break
        skip = next_skip
        page += 1
        if page >= args.max_pages:
            raise RuntimeError(
                f"Reached --max-pages={args.max_pages} before /search pagination completed."
            )
    if not groups:
        raise RuntimeError("OrthoDB /search returned no groups for the pinned taxa and clade.")

    group_rows: list[dict[str, Any]] = []
    map_rows: list[dict[str, Any]] = []
    candidate_records: list[tuple[str, list[dict[str, Any]]]] = []
    for index, gid in enumerate(sorted(groups), 1):
        payload, _, meta = fetch_raw(
            "orthologs",
            {"id": gid},
            raw_dir / "orthologs" / f"{gid}.json",
            0,
        )
        assert payload is not None
        provenance["requests"].append(meta)
        members = taxon_members(payload)
        arab_ids = members.get(ARABIDOPSIS, [])
        rice_ids = members.get(RICE, [])
        if not arab_ids or not rice_ids:
            group_rows.append({
                "group_id": gid,
                "arabidopsis_member_count": len(arab_ids),
                "rice_member_count": len(rice_ids),
                "fasta_record_count": 0,
                "arabidopsis_unique_mappings": 0,
                "rice_unique_mappings": 0,
                "qualifies": False,
                "exclusion_reason": "missing_one_or_both_study_taxa_in_orthologs_response",
            })
            for taxid, member_ids in ((ARABIDOPSIS, arab_ids), (RICE, rice_ids)):
                for member_id in member_ids:
                    map_rows.append(_mapping_row(
                        gid,
                        member_id,
                        taxid,
                        "excluded_group_missing_other_taxon",
                        "The /orthologs response does not include both study taxa.",
                    ))
            continue

        params = {"id": gid, "species": f"{ARABIDOPSIS},{RICE}"}
        fasta_path = raw_dir / "fasta" / f"{gid}.faa"
        _, fasta_raw, fasta_meta = fetch_raw(
            "fasta",
            params,
            fasta_path,
            args.request_interval,
        )
        provenance["requests"].append(fasta_meta)
        fasta_records = parse_fasta(fasta_raw.decode("utf-8"))
        rows, mapped, counts = map_group_members(
            gid,
            members,
            fasta_records,
            arab_proteins,
            rice_proteins,
        )
        map_rows.extend(rows)
        qualifies = bool(mapped[ARABIDOPSIS] and mapped[RICE])
        group_rows.append({
            "group_id": gid,
            "arabidopsis_member_count": len(arab_ids),
            "rice_member_count": len(rice_ids),
            "fasta_record_count": counts["fasta_record_count"],
            "arabidopsis_unique_mappings": counts["complete_unique_arabidopsis"],
            "rice_unique_mappings": counts["complete_unique_rice"],
            "missing_from_orthodb_fasta": counts["missing_from_orthodb_fasta"],
            "duplicate_member_in_orthologs_response": counts["duplicate_member_in_orthologs_response"],
            "duplicate_member_in_orthodb_fasta": counts["duplicate_member_in_orthodb_fasta"],
            "fasta_member_not_listed_by_orthologs": counts["fasta_member_not_listed_by_orthologs"],
            "unmatched": counts["unmatched"],
            "ambiguous_sequence_match": counts["ambiguous_sequence_match"],
            "incomplete_sequence": counts["incomplete_sequence"],
            "qualifies": qualifies,
            "exclusion_reason": "" if qualifies else "no_complete_unique_mapping_in_both_species",
        })
        if qualifies:
            candidate_records.append((gid, mapped[ARABIDOPSIS]))
            if len(candidate_records) >= args.max_groups:
                print(
                    f"Reached the requested maximum of {args.max_groups} qualifying groups "
                    f"after examining {index}/{len(groups)} candidates; stopping early.",
                    flush=True,
                )
                break
        if index % 25 == 0:
            print(
                f"Processed {index}/{len(groups)} candidate OrthoDB groups; "
                f"found {len(candidate_records)}/{args.max_groups} qualifying groups",
                flush=True,
            )

    candidate_records.sort(key=lambda item: item[0])
    selected = candidate_records[:args.max_groups]
    scan_stopped_early = len(group_rows) < len(groups)
    reference_rows: list[dict[str, str]] = []
    query_records: list[tuple[str, str]] = []
    for gid, arab_unique in selected:
        representative = sorted(
            arab_unique,
            key=lambda record: (-len(record["sequence"]), record["accession"]),
        )[0]
        accession = representative["accession"]
        reference_rows.append({"gene_id": accession, "family_id": gid})
        query_records.append((f"{accession}|{gid}", representative["sequence"]))

    group_fields = [
        "group_id", "arabidopsis_member_count", "rice_member_count", "fasta_record_count",
        "arabidopsis_unique_mappings", "rice_unique_mappings",
        "missing_from_orthodb_fasta", "duplicate_member_in_orthologs_response",
        "duplicate_member_in_orthodb_fasta", "fasta_member_not_listed_by_orthologs",
        "unmatched", "ambiguous_sequence_match", "incomplete_sequence",
        "qualifies", "exclusion_reason",
    ]
    map_fields = [
        "group_id", "orthodb_gene_id", "taxid", "ncbi_protein_accession",
        "sequence_sha256", "mapping_status", "reason", "fasta_header",
        "expected_member_occurrences",
    ]
    write_tsv(out / "orthodb_groups.tsv", group_fields, group_rows)
    write_tsv(out / "orthodb_gene_map.tsv", map_fields, map_rows)
    write_tsv(out / "orthodb_reference.tsv", ["gene_id", "family_id"], reference_rows)
    fasta_content = "".join(f">{header}\n{sequence}\n" for header, sequence in query_records)
    write_text_atomic(out / "query_families.fasta", fasta_content)

    provenance["selection"] = {
        "groups_found_by_search": len(groups),
        "groups_checked_with_orthologs": len(group_rows),
        "qualifying_groups": len(candidate_records),
        "selected_groups": len(selected),
        "scan_stopped_early": scan_stopped_early,
        "unexamined_candidate_groups": len(groups) - len(group_rows),
        "selection_is_lexically_complete": True,
        "selected_group_ids": [gid for gid, _ in selected],
        "requested_maximum": args.max_groups,
        "minimum_recommended_groups": 10,
        "meets_minimum_recommended_groups": len(selected) >= 10,
    }
    output_paths = (
        out / "orthodb_groups.tsv",
        out / "orthodb_gene_map.tsv",
        out / "orthodb_reference.tsv",
        out / "query_families.fasta",
    )
    provenance["outputs"] = {
        path.name: {"path": display_path(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for path in output_paths
    }
    raw_files = [
        path for path in sorted(raw_dir.rglob("*"))
        if path.is_file() and not path.name.endswith(".tmp")
    ]
    provenance["raw_files"] = [
        {"path": display_path(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for path in raw_files
    ]
    provenance_path = out / "orthodb_provenance.json"
    write_text_atomic(
        provenance_path,
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
    )
    return provenance


def validate_request_interval(interval: float) -> None:
    if interval < 1.0:
        raise ValueError("--request-interval must be at least 1.0 seconds")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arabidopsis-proteins", type=Path, required=True)
    parser.add_argument("--rice-proteins", type=Path, required=True)
    parser.add_argument("--raw-dir", type=Path, default=Path("study/data/raw/orthodb_v11"))
    parser.add_argument("--output-dir", type=Path, default=Path("study/data/processed"))
    parser.add_argument("--page-size", type=int, default=1000)
    parser.add_argument("--max-pages", type=int, default=10000)
    parser.add_argument("--max-groups", type=int, default=20)
    parser.add_argument(
        "--request-interval",
        type=float,
        default=1.1,
        help="Minimum seconds between fresh /fasta requests; OrthoDB documents a 1 request/second limit.",
    )
    args = parser.parse_args()
    if args.page_size < 1 or args.max_groups < 1 or args.max_pages < 1:
        parser.error("page size, max pages, and max groups must be positive")
    try:
        validate_request_interval(args.request_interval)
    except ValueError as exc:
        parser.error(str(exc))
    result = run(args)
    print(json.dumps(result["selection"], indent=2))
    if result["selection"]["selected_groups"] < 10:
        print("WARNING: fewer than 10 qualifying groups; do not force mappings.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
