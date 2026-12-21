# Synteny comparison provenance

REACTR performs two biologically distinct analyses. Their inputs and output paths must not be mixed.

## Within-species duplication analysis

For each of target and base, diamond_self_blastp searches that species' remapped proteome against its own DIAMOND database. The resulting data/mcscanx/{species}.blast is paired only with data/mcscanx/{species}.gff in MCScanX.

Outputs are species-scoped:

- data/mcscanx/{species}.collinearity: within-species MCScanX blocks.
- data/mcscanx/{species}.gene_type: MCScanX duplicate-gene-classifier output.
- data/mcscanx/{species}.within_species_collinear_pairs.tsv: within-species pairs with block IDs.

The MCScanX duplicate-gene-classifier output is the per-species source for its tandem, proximal, segmental, dispersed, and singleton classifications. The pair TSV preserves within-species collinear pairs and block IDs for downstream review; it is not a WGD assertion. A pair in this namespace is a candidate paralogous/duplicated relationship, not an ortholog pair. MCScanX duplicate categories and collinear blocks are evidence, not by themselves proof of a whole-genome duplication event.

## Cross-species orthology and conservation

Two separate DIAMOND searches are run: target against base and base against target. They are combined only for the cross-species MCScanX run, using the merged target/base coordinate GFF. Its outputs are:

- data/blast/target_vs_base.tsv and data/blast/base_vs_target.tsv: directed cross-species similarity results.
- data/mcscanx/target_base.blast and target_base.collinearity: cross-species MCScanX inputs and result.
- data/mcscanx/all_pairs.tsv: cross-species syntenic pairs, restored through the Issue 7 reversible species ID maps to the original protein FASTA identifiers.

The conservation/Ka/Ks checkpoint consumes this cross-species pair file together with the query-family BLAST pair registry. It does not consume either species' within-species WGD-pair file. Thus ortholog candidates cannot be re-labelled as within-species paralogs by sharing a downstream filename.

## Interpretation limits

A cross-species syntenic pair supports a conserved/orthologous relationship in the context of the similarity and synteny evidence; it is not a within-species duplication. Within-species collinearity and MCScanX duplicate categories are separate evidence for paralogy. Tandem, proximal, segmental, and WGD interpretations should follow the relevant within-species MCScanX output and the study's chosen biological criteria. Scientific interpretation of these categories requires human review.

The synthetic provenance tests verify that cross-species output accepts one target and one base identifier, restores original IDs, and rejects same-species pairs.
