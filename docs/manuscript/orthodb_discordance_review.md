# OrthoDB v11 discordant-hit review and gene-level sensitivity analysis

This is a post hoc annotation/sequence review of the 32 rice protein accessions classified as outside the uniquely mapped OrthoDB v11 reference membership in the 20-group pilot. It does not independently establish orthology, paralogy or function. The input is the archived target-side BLASTP output and checksum-frozen rice proteome/GFF3 from full-study run #51241420309 (source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`), extracted in evaluation workflow #51473356590. The accession-by-accession results are in [discordant_hit_review.tsv](../../study/results/publication_evidence/run20/orthology/discordant_hit_review.tsv).

## Why the original 32/69 should not be treated as 32 biological errors

Every one of the 69 prediction accessions maps uniquely to the frozen target proteome. The 32 records outside their selected OrthoDB group are therefore not unexplained target-accession mapping failures. They fall into these post hoc review categories:

| Category | Accessions | Interpretation |
| --- | ---: | --- |
| Annotated related-family members / probable paralogs | 13 | For example, additional rice bZIP factors, GDSL esterases/lipases, RLT2, a mitochondrial pterin dehydratase, a tRNA methyltransferase and peroxisomal citrate synthase. |
| Shared-domain or remote homology | 10 | Includes sterol methyltransferase-family matches, related flavoprotein reductases, gamma-tubulin complex components and short bromodomain matches. |
| Additional transcript isoforms at loci already represented in the reference | 3 | These are accession-level extras, not additional gene loci. |
| Potential family member omitted because the OrthoDB sequence was incomplete | 1 | A rice chloroplastic phosphoglycerate kinase with a near-full-length, high-identity match; its OrthoDB reference record was flagged incomplete by the exact-sequence mapper. |
| Unresolved partial match | 4 | The annotation and local BLAST HSP alone do not establish membership. |
| Unresolved short local match | 1 | A 76-aa local HSP is insufficient to assign family membership. |

The 32 protein accessions correspond to 26 distinct rice GFF3 gene IDs. The category labels are intentionally conservative. “Related-family member” and “shared-domain/remote homology” are annotation-informed descriptions of candidate relationships, not phylogeny-supported orthology calls. In particular, a BLAST HSP against a broad family or conserved domain is not enough to assign a candidate to one specific orthogroup.

## Protein-level and gene-level counts

At the protein-accession level, the pilot has TP=37, FP=32 and FN=4 (precision=0.5362, recall=0.9024, F1=0.6727). The target GFF3 was then used to collapse protein accessions to gene IDs within each query family. This yielded 57 gene-level candidates from the 69 protein records and counts of TP=37, FP=20, FN=4 (precision=0.6491, recall=0.9024, F1=0.7551). Per-family counts are in [gene_level_metrics.tsv](../../study/results/publication_evidence/run20/orthology/gene_level_metrics.tsv).

The gene-level analysis is a sensitivity analysis using the same predictions, assemblies, 20 query groups and OrthoDB membership set. It changes the counting unit to avoid treating multiple transcript/protein accessions from one annotated locus as independent genes. It is not an independent benchmark and does not resolve whether the unresolved or related-family candidates are true family members. Both units are reported because the accession-level count describes protein records while the gene-level count more closely approximates distinct annotated loci.

## Reproduction and limitations

The accession review table preserves query group, query protein, rice protein accession, GFF3 gene ID, identity, query coverage, alignment length, annotation and review category. Coverage values are descriptive post hoc metrics: **no coverage filter was used in the target BLASTP selection**. The evaluation used E-value <= 1e-10, identity >= 15%, and up to five selected hits per query. The original target BLASTP table and GFF3 are in the archived study/evaluation artifacts, not assumed to be present in a fresh checkout. Recover them from the linked full-study and study-evaluation releases before attempting to reproduce the review from raw data.

OrthoDB is a computational reference, not biological ground truth. A larger random sample of groups and a separate comparator (for example OrthoFinder or an independently specified BLASTP-only baseline) have not yet been run. The present 20 groups were selected lexicographically and must not be presented as a random benchmark.
