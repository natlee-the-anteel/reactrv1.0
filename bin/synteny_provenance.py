"""Provenance checks for within-species and cross-species synteny pairs."""

import csv


def selected_protein_ids(isoform_map_path):
    """Return mapped-gene -> original selected-protein IDs from an isoform audit TSV."""
    selected = {}
    with open(isoform_map_path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_transformed", "protein_original", "status"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Invalid isoform map header in {isoform_map_path}")
        for row in reader:
            if row["status"] == "selected" and row["gene_transformed"]:
                gene_id = row["gene_transformed"]
                protein_id = row["protein_original"]
                selected.setdefault(gene_id, []).append(protein_id)
    return selected


def restore_cross_species_pair(
    gene1, gene2, target_map, base_map, target_isoforms=None, base_isoforms=None
):
    """Restore a cross-species pair as original protein IDs; reject same-species leakage."""
    isoforms = {
        "target": target_isoforms or {},
        "base": base_isoforms or {},
    }

    def restore(identifier):
        for expected_species, mapping in (("target", target_map), ("base", base_map)):
            try:
                species, kind, original = mapping.restore(identifier)
            except KeyError:
                continue
            if species != expected_species:
                raise ValueError(f"Identifier {identifier!r} belongs to unexpected species {species!r}")
            if kind == "gene":
                try:
                    selected = isoforms[species][identifier]
                    if len(selected) != 1:
                        raise ValueError(
                            f"Expected one selected protein for longest-policy gene {identifier!r}; found {len(selected)}"
                        )
                    original = selected[0]
                except KeyError as exc:
                    raise ValueError(
                        f"Selected protein for longest-policy gene {identifier!r} is absent from its isoform map"
                    ) from exc
            elif kind != "protein":
                raise ValueError(
                    f"Cross-species MCScanX pair must resolve to a protein or selected gene ID, got {kind!r}"
                )
            return species, original
        raise ValueError(f"MCScanX identifier {identifier!r} is absent from both species maps")

    species1, original1 = restore(gene1)
    species2, original2 = restore(gene2)
    if {species1, species2} != {"target", "base"}:
        raise ValueError(
            "Cross-species synteny pair must contain exactly one target and one base "
            f"identifier; received {species1!r} and {species2!r}"
        )
    return original1, original2
