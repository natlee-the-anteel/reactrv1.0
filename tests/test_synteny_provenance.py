from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from species_id_map import IdentifierMap
from synteny_provenance import restore_cross_species_pair, selected_protein_ids


def test_cross_species_ortholog_pair_restores_original_protein_ids():
    target, base = IdentifierMap(), IdentifierMap()
    target_id = target.add("target", "protein", "XP_TARGET.1")
    base_id = base.add("base", "protein", "NP_BASE.2")
    assert restore_cross_species_pair(target_id, base_id, target, base) == (
        "XP_TARGET.1", "NP_BASE.2"
    )


def test_reverse_order_cross_species_pair_is_supported():
    target, base = IdentifierMap(), IdentifierMap()
    target_id = target.add("target", "protein", "XP_TARGET.1")
    base_id = base.add("base", "protein", "NP_BASE.2")
    assert restore_cross_species_pair(base_id, target_id, target, base) == (
        "NP_BASE.2", "XP_TARGET.1"
    )


def test_within_species_paralog_pair_cannot_enter_cross_species_outputs():
    target, base = IdentifierMap(), IdentifierMap()
    first = target.add("target", "protein", "XP_1")
    second = target.add("target", "protein", "XP_2")
    with pytest.raises(ValueError, match="exactly one target and one base"):
        restore_cross_species_pair(first, second, target, base)


def test_unknown_mcscanx_identifier_fails_closed():
    target, base = IdentifierMap(), IdentifierMap()
    target.add("target", "protein", "XP_1")
    with pytest.raises(ValueError, match="absent from both species maps"):
        restore_cross_species_pair("not-mapped", "XP_1", target, base)


def test_longest_isoform_gene_ids_restore_to_selected_protein_ids(tmp_path):
    target, base = IdentifierMap(), IdentifierMap()
    gene = target.add("target", "gene", "geneA")
    protein = target.add("target", "protein", "XP_A.1")
    base_protein = base.add("base", "protein", "NP_B.1")
    audit = tmp_path / "isoforms.tsv"
    audit.write_text(
        "gene_transformed\tprotein_original\tstatus\n"
        f"{gene}\tXP_A.1\tselected\n",
        encoding="utf-8",
    )
    selected = selected_protein_ids(audit)
    assert restore_cross_species_pair(
        gene, base_protein, target, base, target_isoforms=selected
    ) == ("XP_A.1", "NP_B.1")


def test_missing_selected_isoform_mapping_fails_closed():
    target, base = IdentifierMap(), IdentifierMap()
    gene = target.add("target", "gene", "geneA")
    base_protein = base.add("base", "protein", "NP_B.1")
    with pytest.raises(ValueError, match="[Ss]elected protein"):
        restore_cross_species_pair(gene, base_protein, target, base)


def test_synthetic_paralogs_and_orthologs_stay_in_separate_comparison_types():
    target, base = IdentifierMap(), IdentifierMap()
    target_a = target.add("target", "protein", "XP_TA.1")
    target_b = target.add("target", "protein", "XP_TB.1")
    base_a = base.add("base", "protein", "NP_BA.1")
    base_b = base.add("base", "protein", "NP_BB.1")

    # Known within-species paralog candidates are rejected by the cross-species exporter.
    with pytest.raises(ValueError, match="exactly one target and one base"):
        restore_cross_species_pair(target_a, target_b, target, base)
    with pytest.raises(ValueError, match="exactly one target and one base"):
        restore_cross_species_pair(base_a, base_b, target, base)

    # The known between-species ortholog candidate is accepted and restored.
    assert restore_cross_species_pair(target_a, base_a, target, base) == (
        "XP_TA.1", "NP_BA.1"
    )


def test_synthetic_mcscanx_collinearity_keeps_self_pairs_and_orthologs_distinct():
    from mcscanx_collinearity import parse_collinearity_lines

    target, base = IdentifierMap(), IdentifierMap()
    target_a = target.add("target", "protein", "XP_TA.1")
    target_b = target.add("target", "protein", "XP_TB.1")
    base_a = base.add("base", "protein", "NP_BA.1")
    base_b = base.add("base", "protein", "NP_BB.1")

    target_self = parse_collinearity_lines([
        "## Alignment 1: score=100 e_value=1e-10 N=1\\n",
        f"  0-1: {target_a} {target_b} 1e-20\\n",
    ])
    base_self = parse_collinearity_lines([
        "## Alignment 2: score=90 e_value=1e-8 N=1\\n",
        f"  0-1: {base_a} {base_b} 1e-18\\n",
    ])
    cross_species = parse_collinearity_lines([
        "## Alignment 3: score=110 e_value=1e-12 N=1\\n",
        f"  0-1: {target_a} {base_a} 1e-25\\n",
    ])

    assert [(a, b) for a, b, _ in target_self] == [(target_a, target_b)]
    assert [(a, b) for a, b, _ in base_self] == [(base_a, base_b)]
    assert [
        restore_cross_species_pair(a, b, target, base)
        for a, b, _ in cross_species
    ] == [("XP_TA.1", "NP_BA.1")]
