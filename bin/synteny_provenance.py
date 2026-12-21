"""Provenance checks for within-species and cross-species synteny pairs."""

def restore_cross_species_pair(gene1, gene2, target_map, base_map):
    """Restore a cross-species pair and reject same-species pair leakage."""
    def restore(identifier):
        for expected_species, mapping in (("target", target_map), ("base", base_map)):
            try:
                species, _kind, original = mapping.restore(identifier)
            except KeyError:
                continue
            if species != expected_species:
                raise ValueError(f"Identifier {identifier!r} belongs to unexpected species {species!r}")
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
