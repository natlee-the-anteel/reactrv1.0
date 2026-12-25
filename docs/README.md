# REACTR documentation

Use this index to find the user guide and technical references.

## Getting started

- [Installation](installation.md) — automated setup, optional assets, HPC, and containers.
- [Container quick start](containers.md) — pinned OCI/Apptainer recipes, offline demo, CI publication, mounts, and resource guidance.
- [Configuration](../config/README.md) — active config files, required selectors, query FASTA, and validation command.
- [User configuration reference](user_configuration.md) — MCScanX parameters, thresholds, validation rules, and units.
- [Input and output specification](inputs_outputs.md) — expected inputs and principal output locations.
- [Troubleshooting](troubleshooting.md) — common configuration, environment, and workflow issues.

## Methods and scientific behavior

- [Methods and module reference](methods.md) — map of data-preparation and analysis modules.
- [CDS reconstruction](cds_reconstruction.md) — strand order, GFF3 phase, identifiers, and biological limitations.
- [Independent sequence reference validation](sequence_reference_validation.md) — checksum-pinned transcript/CDS/protein comparisons, translation QC, mapping exceptions, and limitations.
- [Isoform handling](isoform_handling.md) — GFF3 hierarchy, preserve/longest policies, and audit mapping.
- [Target-side BLAST](target_blast.md) — result filters, validation, and no-hit behavior.
- [MCScanX parameters](mcscanx_parameters.md) — pinned version and verified command-line semantics.
- [Optional phylogeny and QC](optional_phylogeny_and_qc.md) — trimming, outgroups, and scientific QC outputs.
- [Optional tools and licenses](optional_tools_and_licenses.md) — third-party software, database, and license notes.
- [Synteny provenance](synteny_provenance.md) — identifier and collinearity provenance.

## Reproducibility and operations

- [Run provenance](run_provenance.md) — assembly, checksum, software, and configuration records.
- [Resource profiles](resources.md) — local and Slurm execution profiles and resource requests.
- [CI](ci.md) — automated tests, installation checks, and real-data integration.
- [Benchmark methodology and results](benchmarks.md) — frozen 1/5/20-family design, measured medians/ranges, runner caveats and reproduction.
- [Batch manifests](batch_manifests.md) — multi-species and comparison manifest behavior.

## Heredity Computer Note and publication evidence

- [Heredity Computer Note and evidence package](manuscript/README.md) — Computer Note manuscript, standalone user manual, author-input checklist, evidence matrix, software inventory, supplementary data and release gates.
- [Third-party notices](../THIRD_PARTY_NOTICES.md) and [detailed license review](optional_tools_and_licenses.md) — preliminary upstream terms and outstanding release audit.

## Development and release

- [Repository layout](repository_layout.md) — root-level policy, compatibility entry points, and directory tree.

- [Engineering review](engineering_audit.md) — historical 20 December engineering snapshot; current publication status is in the research manuscript evidence package.
- [Release and citation](release_and_citation.md) — release checklist, citation metadata, and publication claims.
- [Repository changelog](../CHANGELOG.md)
- [Contributing](../CONTRIBUTING.md)
- [Security policy](../SECURITY.md)

## Visual references

- [Main pipeline diagram](diagrams/MainPipelineRuleGraph.svg) — analysis stages and dependencies.
- [Dataset preparation diagram](diagrams/LoadDatasetsRuleGraph.svg) — assembly and preprocessing stages.
- [Validation summary](validation/REACTR-Validation-Summary-Table.pdf) — archived project validation report; review its methods and limitations before citing results.
