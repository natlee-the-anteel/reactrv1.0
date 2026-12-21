# Optional phylogeny controls and gene-model QC

Configuration exposes phylogeny.trimming.enabled (default false) and phylogeny.outgroup (default empty). When enabled, IQ-TREE input is passed through trimAl automated1; the original MUSCLE alignment remains unchanged and the trimmed alignment is retained beside the tree. A configured outgroup must exactly match an alignment FASTA identifier or inference fails. IQ-TREE receives the outgroup with -o. Rooting does not establish that the selected taxon is biologically appropriate.

Trimming can remove informative sites and change topology/support. Compare trimmed and untrimmed results for publication analyses. trimAl 1.4.1 is pinned in the phylogeny environment.

The gene_model_qc.json report checks GFF3 child feature overlaps, parent references, contig/strand consistency, CDS frame length, an ATG start heuristic, terminal stops, and internal stop codons. The ATG check is not universal; alternative starts, partial models, genetic codes, and annotation conventions may create legitimate exceptions. Intron sequence composition, splice motifs, transcript completeness, and experimental function are not assessed. These are triage flags, not biological validation.

Primer3 and FlashFry outputs have adjacent status JSON sidecars marked in_silico_prediction and experimentally_validated=false. Computational checks and scores do not establish wet-lab efficacy, specificity in the biological sample, successful amplification, or successful editing. FlashFry still consumes the spliced CDS input, not a genomic-locus validation reference.
