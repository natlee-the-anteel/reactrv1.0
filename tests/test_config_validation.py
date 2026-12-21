import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import pytest

from config_validation import validate_user_config


VALID = {
    "taxon_ids": {"target": 123, "base": 456},
    "allow_taxon_discovery": True,
    "queries": {"DELLA": ">seq1\nMKK"},
    "mcscanx": {"s": 5, "g": -1, "m": 25, "e": 1e-5},
}


def test_valid_minimal_user_configuration_is_accepted():
    validate_user_config(VALID)


def test_assembly_accessions_can_resolve_both_species():
    config = {
        "assembly_accessions": {"target": "GCA_1", "base": "GCA_2"},
        "queries": VALID["queries"],
        "mcscanx": VALID["mcscanx"],
    }
    validate_user_config(config)


@pytest.mark.parametrize(
    ("update", "message"),
    [
        ({"taxon_ids": {"target": 1}}, "base entry"),
        ({"queries": {}}, "at least one"),
        ({"queries": {"bad name": ">seq\nAA"}}, "query names"),
        ({"queries": {"DELLA": "MKK"}}, "FASTA header"),
        ({"queries": {"DELLA": ""}}, "FASTA sequence"),
        ({"mcscanx": {"s": 0, "g": -1, "m": 25, "e": 1e-5}}, "positive integer"),
    ],
)
def test_invalid_configuration_fails_early(update, message):
    config = {**VALID, **update}
    with pytest.raises(ValueError, match=message):
        validate_user_config(config)


def test_missing_species_selectors_are_rejected():
    config = {key: value for key, value in VALID.items() if key != "taxon_ids"}
    with pytest.raises(ValueError, match="assembly_accessions.*or.*taxon_ids"):
        validate_user_config(config)


def test_missing_mcscanx_section_is_rejected():
    config = {key: value for key, value in VALID.items() if key != "mcscanx"}
    with pytest.raises(ValueError, match="missing 'mcscanx'"):
        validate_user_config(config)


def test_resource_requests_must_be_positive_integers():
    config = {**VALID, "resources": {"blast_mem_mb": 0}}
    with pytest.raises(ValueError, match="positive integer"):
        validate_user_config(config)


def test_flashfry_heap_must_fit_inside_declared_job_memory():
    config = {**VALID, "flashfry_heap_mb": 6144, "resources": {"flashfry_mem_mb": 6144}}
    with pytest.raises(ValueError, match="smaller than resources.flashfry_mem_mb"):
        validate_user_config(config)


def test_taxon_discovery_requires_explicit_opt_in():
    config = {**VALID, "allow_taxon_discovery": False}
    with pytest.raises(ValueError, match="explicit NCBI assembly_accessions"):
        validate_user_config(config)
