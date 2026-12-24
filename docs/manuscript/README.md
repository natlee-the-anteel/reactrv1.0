# REACTR research article and evidence package

This folder contains a journal-neutral research-article draft and the machine-readable evidence needed to inspect its claims. It is not a venue-formatted submission: the maintainer has not selected a journal, and the author must revise and approve the prose, declarations, figures and references before submission.

The case study uses frozen *Arabidopsis thaliana* base/reference assembly GCF_000001735.4 and *Oryza sativa* subsp. *japonica* target assembly GCF_001433935.1. The full workflow completed 2,456/2,456 Snakemake steps. The OrthoDB v11 pilot, same-assembly CDS comparison and nine-replicate performance matrix are reported with their denominators, exceptions, provenance and limitations. No wet-lab or experimental functional validation is claimed.

## Contents

- [Research article draft](manuscript.md) — title, abstract, methods, results, discussion, conclusions, data availability, author declarations and references.
- [Evidence status](evidence_status.md) — current evidence, supported claims, limitations and release status.
- [Claim/evidence matrix](claim_evidence_matrix.csv) — source artifact, verdict and wording guardrail for each quantitative or scientific claim.
- [Software/version inventory](software_inventory.md) — distinguishes observed runtime versions from dependency pins and unresolved versions.
- [Third-party notices](../../THIRD_PARTY_NOTICES.md) and [detailed license review](../optional_tools_and_licenses.md) — preliminary license terms and unresolved release-specific checks.
- [Release checklist](release_checklist.md) — completed evidence and the remaining software/publication gates.
- [Submission notes](submission_notes.md) — journal-neutral structure and the later venue-formatting process.
- [Supplementary materials and data](supplementary_materials.md) — durable data archives, compact committed results, generated tables and figure sources.

## Generated evidence inventory

The [generated inventory](generated/evidence_inventory.md) and [CSV](generated/evidence_inventory.csv) are based on the original source inputs collected under [generated/](generated/). The [source manifest](generated/source-manifest.json) maps each of the nine benchmark replicates to its original workflow artifact ID, ZIP checksum and embedded record checksum; it also identifies the exact validation report and committed OrthoDB/CDS summary files used. The inventory is deliberately claim-safe: software validation, benchmark completion, OrthoDB pilot concordance and same-assembly sequence consistency are reported as separate evidence types.

## Build the compact evidence inventory

The development helper can emit a claim-safe inventory from a validation report and/or raw benchmark JSONL:

```bash
python scripts/build_manuscript_evidence.py \\
  --validation path/to/validation-summary.json \\
  --benchmark-jsonl path/to/benchmark-raw.jsonl \\
  --output-dir manuscript-evidence-build
```

Omit either input when it is not available; the builder records missing validation evidence as `NOT PROVIDED` rather than inventing a result. The committed benchmark tables/plots remain the authoritative archived run outputs.

## Reproduce the reported evidence

The case-study data are pinned by NCBI assembly accessions and checksums. The source workflow archive is [study run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309), with its [durable run archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The OrthoDB evaluation, CDS evaluation and controlled benchmark have separate durable releases linked in [supplementary materials](supplementary_materials.md).

The controlled benchmark is [workflow run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066). Its nine records all completed successfully; median wall times for the 1-, 5- and 20-family workloads were 79.0, 112.7 and 192.4 minutes. These values are descriptive observations on heterogeneous hosted runners, not a hardware-normalized scaling law.

Use the [evidence status](evidence_status.md) and [claim/evidence matrix](claim_evidence_matrix.csv) before reusing any result. Do not treat automated tests as biological validation, same-assembly NCBI agreement as experimental truth, or OrthoDB concordance as a complete orthology benchmark.

## Author revision required

This text was drafted with ChatGPT assistance at the maintainer's request. The author(s) must revise the text in their own scholarly voice, verify all scientific interpretations and citations, complete the declarations, and follow the selected journal's current AI-use policy. No journal has been selected, and no journal-specific page, word, figure or formatting limit is implied here.
