"""Early validation for the public REACTR configuration.

Keep validation independent of Snakemake so it can be unit-tested without
installing the workflow engine or external bioinformatics tools.
"""
from __future__ import annotations

import math
import re
from collections.abc import Mapping


def _require_mapping(config: Mapping, key: str) -> Mapping:
    value = config.get(key)
    if not isinstance(value, Mapping):
        raise ValueError(f"config.yaml: '{key}' must be a mapping.")
    return value


def validate_user_config(config: Mapping) -> None:
    """Validate required user-facing inputs and currently parameterized options."""
    if not isinstance(config, Mapping):
        raise ValueError("config.yaml: configuration root must be a mapping.")

    # Each species must be resolvable by at least one supported NCBI identifier.
    selectors = []
    for key in ("assembly_accessions", "taxon_ids"):
        value = config.get(key)
        if value is not None:
            if not isinstance(value, Mapping):
                raise ValueError(f"config.yaml: '{key}' must be a mapping.")
            selectors.append((key, value))
    if not selectors:
        raise ValueError(
            "config.yaml: define 'assembly_accessions' or 'taxon_ids' "
            "with target and base entries."
        )
    for species in ("target", "base"):
        if not any(values.get(species) not in (None, "") for _, values in selectors):
            raise ValueError(
                f"config.yaml: provide a {species} entry in 'assembly_accessions' "
                "or 'taxon_ids'."
            )

    if config.get("allow_taxon_discovery", False) is not True:
        accessions = config.get("assembly_accessions", {})
        if not isinstance(accessions, Mapping):
            raise ValueError("config.yaml: 'assembly_accessions' must be a mapping.")
        missing = [species for species in ("target", "base") if not accessions.get(species)]
        if missing:
            raise ValueError(
                "config.yaml: explicit NCBI assembly_accessions are required for "
                + ", ".join(missing)
                + "; set allow_taxon_discovery: true only for exploratory taxon-based runs."
            )

    queries = _require_mapping(config, "queries")
    if not queries:
        raise ValueError("config.yaml: 'queries' must contain at least one named FASTA query.")
    for name, sequence in queries.items():
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            raise ValueError(
                "config.yaml: query names may contain only letters, numbers, '.', '_' and '-'."
            )
        if not isinstance(sequence, str) or not sequence.strip():
            raise ValueError(f"config.yaml: query '{name}' must contain FASTA sequence text.")
        if not re.search(r"(?m)^\s*>\S+", sequence):
            raise ValueError(
                f"config.yaml: query '{name}' must contain at least one FASTA header "
                "beginning with '>'."
            )

    _validate_resource_config(config)

    if "mcscanx" in config:
        from mcscanx_config import validate_mcscanx_config
        validate_mcscanx_config(config["mcscanx"])
    else:
        raise ValueError(
            "config.yaml: missing 'mcscanx' options; explicitly configure s, g, m, and e."
        )

    _validate_thresholds(config.get("thresholds"))



def _validate_resource_config(config: Mapping) -> None:
    """Validate scheduler resource requests and keep the FlashFry heap within its job memory."""
    resources = config.get("resources", {})
    if not isinstance(resources, Mapping):
        raise ValueError("config.yaml: 'resources' must be a mapping.")
    for name, value in resources.items():
        if not isinstance(name, str) or not name.endswith(("_mb", "_min")):
            raise ValueError(f"config.yaml: unsupported resource key {name!r}; use *_mb or *_min.")
        if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
            raise ValueError(f"config.yaml: resources.{name} must be a positive integer.")

    heap_mb = config.get("flashfry_heap_mb", 4096)
    flashfry_mem_mb = resources.get("flashfry_mem_mb", 6144)
    if isinstance(heap_mb, bool) or not isinstance(heap_mb, int) or heap_mb <= 0:
        raise ValueError("config.yaml: 'flashfry_heap_mb' must be a positive integer.")
    if heap_mb >= flashfry_mem_mb:
        raise ValueError(
            "config.yaml: 'flashfry_heap_mb' must be smaller than resources.flashfry_mem_mb "
            "to leave memory for the JVM and operating system."
        )

def _validate_thresholds(value: object) -> None:
    """Validate exposed scientific thresholds before expensive workflow work."""
    if not isinstance(value, Mapping):
        raise ValueError("config.yaml: 'thresholds' must be a mapping.")
    schema = {
        "blast": {"target_evalue":"positive", "target_min_identity":"percent",
                  "target_max_hits_per_query":"positive_int", "target_max_target_seqs":"positive_int",
                  "base_evalue":"positive", "base_max_target_seqs":"positive_int"},
        "hmmer": {"min_protein_length":"positive_int", "sequence_evalue":"positive",
                  "domain_evalue":"positive", "query_cpus":"positive_int", "combined_cpus":"positive_int"},
        "iqtree": {"duplicate_identity":"fraction", "ultrafast_bootstrap_replicates":"positive_int",
                   "threads":"positive_int"},
        "meme": {"motifs":"positive_int", "min_width":"positive_int", "max_width":"positive_int"},
        "primers": {"optimal_size":"positive_int", "min_size":"positive_int", "max_size":"positive_int",
                    "min_tm":"positive", "optimal_tm":"positive", "max_tm":"positive",
                    "search_max_mismatches":"nonnegative_int"},
    }
    for section, fields in schema.items():
        settings = value.get(section)
        if not isinstance(settings, Mapping):
            raise ValueError(f"config.yaml: 'thresholds.{section}' must be a mapping.")
        for key, kind in fields.items():
            number = settings.get(key)
            label = f"thresholds.{section}.{key}"
            if isinstance(number, bool) or not isinstance(number, (int, float)):
                raise ValueError(f"config.yaml: '{label}' must be numeric.")
            if not math.isfinite(float(number)):
                raise ValueError(f"config.yaml: '{label}' must be finite.")
            valid = {
                "positive": number > 0,
                "positive_int": isinstance(number, int) and number > 0,
                "nonnegative_int": isinstance(number, int) and number >= 0,
                "percent": 0 <= number <= 100,
                "fraction": 0 <= number <= 1,
            }[kind]
            if not valid:
                raise ValueError(f"config.yaml: '{label}' has an invalid {kind} value.")
    primer = value["primers"]
    if not primer["min_size"] <= primer["optimal_size"] <= primer["max_size"]:
        raise ValueError("config.yaml: primer sizes must satisfy min_size <= optimal_size <= max_size.")
    if not primer["min_tm"] <= primer["optimal_tm"] <= primer["max_tm"]:
        raise ValueError("config.yaml: primer Tm must satisfy min_tm <= optimal_tm <= max_tm.")
    if value["meme"]["min_width"] > value["meme"]["max_width"]:
        raise ValueError("config.yaml: MEME min_width must not exceed max_width.")
    for key in ("qpcr_product_size", "validation_product_size", "cloning_product_size"):
        match = re.fullmatch(r"(\d+)-(\d+)", str(primer.get(key, "")))
        if not match or int(match.group(1)) <= 0 or int(match.group(1)) > int(match.group(2)):
            raise ValueError(f"config.yaml: 'thresholds.primers.{key}' must be a valid MIN-MAX range.")
