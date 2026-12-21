"""Helpers for reading query-scoped Snakemake checkpoint manifests."""

from pathlib import Path


def read_domain_manifest(path: str) -> list[str]:
    """Read one domain manifest, ignoring comments and duplicate names."""
    manifest = Path(path)
    if not manifest.is_file():
        return []

    domains = []
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        domain = line.strip()
        if not domain or domain.startswith("#") or domain in seen:
            continue
        seen.add(domain)
        domains.append(domain)
    return domains


def read_pair_manifest(path: str) -> list[str]:
    """Read pair names from a pair-list checkpoint manifest."""
    manifest = Path(path)
    if not manifest.is_file():
        return []

    pairs = []
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        pair = line.strip()
        if not pair or pair.startswith("#") or pair in seen:
            continue
        pairs.append(pair)
        seen.add(pair)
    return pairs
