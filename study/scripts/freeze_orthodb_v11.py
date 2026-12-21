#!/usr/bin/env python3
"""Freeze OrthoDB v11 Viridiplantae groups and map members to NCBI proteins.

The script intentionally uses exact amino-acid sequence identity for mapping.
It does not infer mappings from gene symbols, descriptions, or fuzzy matches.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

API = "https://data.orthodb.org/v11"
LEVEL = 33090
ARABIDOPSIS = 3702
RICE = 39947
USER_AGENT = "REACTR-study/1.0 (reproducible research)"
AA = re.compile(r"^[ABCDEFGHIKLMNPQRSTVWXYZJUO*]+$", re.I)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def request_bytes(url: str, timeout: int = 90) -> bytes:
    request = Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urlopen(request, timeout=timeout) as response:
            return response.read()
    except (HTTPError, URLError) as exc:
        raise RuntimeError(f"OrthoDB request failed: {url}: {exc}") from exc


def api_json(endpoint: str, params: dict[str, Any]) -> tuple[dict[str, Any], str]:
    url = f"{API}/{endpoint}?{urlencode(params)}"
    raw = request_bytes(url)
    try:
        payload = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise ValueError(f"OrthoDB returned non-JSON for {url}") from exc
    if payload.get("status") == "error":
        raise RuntimeError(f"OrthoDB API error for {url}: {payload.get('message')}")
    if "data" not in payload:
        raise ValueError(f"OrthoDB response has no data field: {url}")
    return payload, url


def save_raw(path: Path, raw: bytes) -> dict[str, Any]:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    return {"path": str(path), "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}


def data_items(payload: dict[str, Any]) -> list[Any]:
    data = payload.get("data")
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        return list(data.items())
    raise ValueError("Unexpected OrthoDB data payload type")


def group_id(item: Any) -> str:
    if isinstance(item, str):
        return item
    if isinstance(item, dict):
        for key in ("id", "group", "cluster_id", "og_id"):
            if item.get(key):
                return str(item[key])
    if isinstance(item, (tuple, list)) and item:
        return str(item[0])
    raise ValueError(f"Cannot extract group ID from search item: {item!r}")


def taxon_members(payload: dict[str, Any]) -> dict[int, list[str]]:
    data = payload["data"]
    result: dict[int, list[str]] = {}
    if isinstance(data, dict):
        for taxon, members in data.items():
            try:
                taxid = int(taxon)
            except (TypeError, ValueError):
                continue
            if isinstance(members, dict):
                members = members.get("genes", members.get("data", []))
            if isinstance(members, list):
                result[taxid] = [str(x.get("id", x.get("gene_id", x))) if isinstance(x, dict) else str(x) for x in members]
    elif isinstance(data, list):
        for item in data:
            if isinstance(item, dict) and ("taxid" in item or "species" in item):
                taxid = int(item.get("taxid", item.get("species")))
                members = item.get("genes", item.get("members", []))
                result[taxid] = [str(x.get("id", x)) if isinstance(x, dict) else str(x) for x in members]
    return result


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records = []
    header = None
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header, chunks = line[1:].strip(), []
        elif header is not None:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if not records:
        raise ValueError("No FASTA records found")
    for header, sequence in records:
        # X is a valid ambiguous amino-acid symbol. A terminal stop marker is
        # accepted, but an internal stop is not a valid translated protein.
        if not sequence or not AA.fullmatch(sequence) or "*" in sequence[:-1]:
            raise ValueError(f"Invalid amino-acid FASTA sequence for {header!r}")
    return records


def read_fasta(path: Path) -> list[tuple[str, str]]:
    return parse_fasta(path.read_text(encoding="utf-8"))


def is_complete_sequence(sequence: str, header: str) -> bool:
    """Conservative completeness filter for exact-reference representatives."""
    return "X" not in sequence and "*" not in sequence and "partial" not in header.lower()


def fasta_accession(header: str) -> str:
    token = header.split()[0]
    if "|" in token:
        fields = token.split("|")
        if len(fields) >= 2 and fields[1]:
            return fields[1]
    return token


def load_proteome(path: Path) -> dict[str, list[tuple[str, str]]]:
    by_hash: dict[str, list[tuple[str, str]]] = {}
    for header, sequence in read_fasta(path):
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        by_hash.setdefault(digest, []).append((fasta_accession(header), sequence))
    return by_hash


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def fetch_raw(endpoint: str, params: dict[str, Any], path: Path, min_interval: float) -> tuple[dict[str, Any], dict[str, Any]]:
    url = f"{API}/{endpoint}?{urlencode(params)}"
    raw = request_bytes(url)
    metadata = save_raw(path, raw)
    metadata.update({"url": url, "endpoint": endpoint, "parameters": params})
    if endpoint == "fasta" and min_interval > 0:
        time.sleep(min_interval)
    try:
        payload = json.loads(raw) if endpoint != "fasta" else None
    except json.JSONDecodeError as exc:
        raise ValueError(f"OrthoDB returned invalid JSON: {url}") from exc
    if payload is not None and payload.get("status") == "error":
        raise RuntimeError(f"OrthoDB API error for {url}: {payload.get('message')}")
    return payload, metadata


def run(args: argparse.Namespace) -> dict[str, Any]:
    raw_dir = args.raw_dir
    raw_dir.mkdir(parents=True, exist_ok=True)
    provenance: dict[str, Any] = {
        "schema_version": "1.0.0", "source": "OrthoDB", "release": "v11.0",
        "api_base": API, "level_taxid": LEVEL, "species_taxids": [ARABIDOPSIS, RICE],
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "pagination": {"endpoint": "/search", "take": args.page_size, "pages": []},
        "requests": [], "selection_rule": "lexicographically smallest group IDs among groups with both species and at least one complete, uniquely sequence-mapped member in each species; maximum requested groups",
        "mapping_rule": "exact normalized amino-acid sequence SHA-256 match only; sequences containing X or * and headers marked partial are excluded; no symbol or fuzzy matching",
    }
    groups: set[str] = set()
    skip = 0
    page = 0
    while True:
        params = {"level": LEVEL, "species": f"{ARABIDOPSIS},{RICE}", "skip": skip, "take": args.page_size}
        payload, meta = fetch_raw("search", params, raw_dir / "search" / f"page_{page:05d}.json", 0)
        provenance["pagination"]["pages"].append({**meta, "skip": skip, "returned": len(data_items(payload))})
        items = data_items(payload)
        for item in items:
            groups.add(group_id(item))
        if len(items) < args.page_size:
            break
        skip += len(items)
        page += 1
        if page >= args.max_pages:
            raise RuntimeError("Reached --max-pages before pagination completed; refusing partial search")
    group_rows = []
    map_rows = []
    candidate_records = []
    arab_proteins = load_proteome(args.arabidopsis_proteins)
    rice_proteins = load_proteome(args.rice_proteins)

    for index, gid in enumerate(sorted(groups)):
        payload, meta = fetch_raw("orthologs", {"id": gid}, raw_dir / "orthologs" / f"{gid}.json", 0)
        provenance["requests"].append(meta)
        members = taxon_members(payload)
        arab_ids, rice_ids = members.get(ARABIDOPSIS, []), members.get(RICE, [])
        if not arab_ids or not rice_ids:
            group_rows.append({"group_id": gid, "arabidopsis_member_count": len(arab_ids),
                               "rice_member_count": len(rice_ids), "arabidopsis_unique_mappings": 0,
                               "rice_unique_mappings": 0, "qualifies": False,
                               "exclusion_reason": "missing_one_or_both_species"})
            for taxid, member_ids in ((ARABIDOPSIS, arab_ids), (RICE, rice_ids)):
                for member_id in member_ids:
                    map_rows.append({"group_id": gid, "orthodb_gene_id": member_id, "taxid": taxid,
                                     "ncbi_protein_accession": "", "sequence_sha256": "",
                                     "mapping_status": "excluded_group_missing_other_taxon",
                                     "reason": "group lacks members from both study species"})
            continue
        fasta_url = f"{API}/fasta?{urlencode({'id': gid, 'species': f'{ARABIDOPSIS},{RICE}'})}"
        fasta_raw = request_bytes(fasta_url)
        fasta_meta = save_raw(raw_dir / "fasta" / f"{gid}.faa", fasta_raw)
        fasta_meta.update({"url": fasta_url, "endpoint": "fasta", "parameters": {"id": gid, "species": f"{ARABIDOPSIS},{RICE}"}})
        provenance["requests"].append(fasta_meta)
        if args.request_interval:
            time.sleep(args.request_interval)
        try:
            records = parse_fasta(fasta_raw.decode("utf-8"))
        except UnicodeDecodeError as exc:
            raise ValueError(f"Non-UTF-8 FASTA response for {gid}") from exc
        group_species = {ARABIDOPSIS: [], RICE: []}
        seen_gene_ids = set()
        for header, sequence in records:
            # OrthoDB FASTA headers carry an OrthoDB gene ID, whose prefix encodes taxid.
            match = re.match(r"(\d+)_\d+:", header)
            taxid = int(match.group(1)) if match else None
            if taxid not in group_species:
                continue
            orthodb_id = header.split()[0]
            seen_gene_ids.add(orthodb_id)
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            proteome = arab_proteins if taxid == ARABIDOPSIS else rice_proteins
            matches = proteome.get(digest, [])
            complete = is_complete_sequence(sequence, header)
            status = ("complete_unique_sequence_match" if len(matches) == 1 and complete
                      else "incomplete_sequence" if len(matches) == 1
                      else "unmatched" if not matches else "ambiguous_sequence_match")
            accession = matches[0][0] if status == "complete_unique_sequence_match" else ""
            group_species[taxid].append({"header": header, "sequence": sequence, "digest": digest, "status": status, "accession": accession})
            map_rows.append({"group_id": gid, "orthodb_gene_id": orthodb_id, "taxid": taxid,
                             "ncbi_protein_accession": accession, "sequence_sha256": digest,
                             "mapping_status": status, "reason": "" if status == "complete_unique_sequence_match" else status})
        for taxid, member_ids in ((ARABIDOPSIS, arab_ids), (RICE, rice_ids)):
            for member_id in member_ids:
                if member_id not in seen_gene_ids:
                    map_rows.append({"group_id": gid, "orthodb_gene_id": member_id, "taxid": taxid,
                                     "ncbi_protein_accession": "", "sequence_sha256": "",
                                     "mapping_status": "missing_from_orthodb_fasta", "reason": "member listed by /orthologs but absent from /fasta response"})
        arab_unique = [r for r in group_species[ARABIDOPSIS] if r["status"] == "complete_unique_sequence_match"]
        rice_unique = [r for r in group_species[RICE] if r["status"] == "complete_unique_sequence_match"]
        group_rows.append({"group_id": gid, "arabidopsis_member_count": len(arab_ids),
                           "rice_member_count": len(rice_ids), "arabidopsis_unique_mappings": len(arab_unique),
                           "rice_unique_mappings": len(rice_unique), "qualifies": bool(arab_unique and rice_unique),
                           "exclusion_reason": "" if arab_unique and rice_unique else "no_complete_unique_mapping_in_both_species"})
        if arab_unique and rice_unique:
            candidate_records.append((gid, arab_unique))
    candidate_records.sort(key=lambda item: item[0])
    selected = candidate_records[:args.max_groups]
    reference_rows = []
    query_records = []
    for gid, arab_unique in selected:
        # Deterministic representative: longest complete uniquely mapped sequence, then accession.
        representative = sorted(arab_unique, key=lambda r: (-len(r["sequence"]), r["accession"]))[0]
        accession = representative["accession"]
        reference_rows.append({"gene_id": accession, "family_id": gid})
        query_records.append((f"{accession}|{gid}", representative["sequence"]))
    out = args.output_dir
    write_tsv(out / "orthodb_groups.tsv",
              ["group_id", "arabidopsis_member_count", "rice_member_count", "arabidopsis_unique_mappings", "rice_unique_mappings", "qualifies", "exclusion_reason"], group_rows)
    write_tsv(out / "orthodb_gene_map.tsv",
              ["group_id", "orthodb_gene_id", "taxid", "ncbi_protein_accession", "sequence_sha256", "mapping_status", "reason"], map_rows)
    write_tsv(out / "orthodb_reference.tsv", ["gene_id", "family_id"], reference_rows)
    fasta_path = out / "query_families.fasta"
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    fasta_path.write_text("".join(f">{header}\n{seq}\n" for header, seq in query_records), encoding="utf-8")
    provenance["selection"] = {"groups_found": len(groups), "cross_species_groups": len(group_rows),
                               "qualifying_groups": len(candidate_records), "selected_groups": len(selected),
                               "requested_maximum": args.max_groups}
    provenance["outputs"] = {str(p): {"bytes": p.stat().st_size, "sha256": sha256(p)}
                             for p in (out / "orthodb_groups.tsv", out / "orthodb_gene_map.tsv",
                                       out / "orthodb_reference.tsv", fasta_path)}
    provenance["raw_files"] = [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)}
                               for p in sorted(raw_dir.rglob("*")) if p.is_file()]
    provenance_path = out / "orthodb_provenance.json"
    provenance_path.parent.mkdir(parents=True, exist_ok=True)
    provenance_path.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return provenance


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arabidopsis-proteins", type=Path, required=True)
    parser.add_argument("--rice-proteins", type=Path, required=True)
    parser.add_argument("--raw-dir", type=Path, default=Path("study/data/raw/orthodb_v11"))
    parser.add_argument("--output-dir", type=Path, default=Path("study/data/processed"))
    parser.add_argument("--page-size", type=int, default=1000)
    parser.add_argument("--max-pages", type=int, default=10000)
    parser.add_argument("--max-groups", type=int, default=20)
    parser.add_argument("--request-interval", type=float, default=1.1)
    args = parser.parse_args()
    if args.page_size < 1 or args.max_groups < 1 or args.max_pages < 1:
        parser.error("page size, max pages, and max groups must be positive")
    result = run(args)
    print(json.dumps(result["selection"], indent=2))
    if result["selection"]["selected_groups"] < 10:
        print("WARNING: fewer than 10 qualifying groups; do not force mappings.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
