# Repository layout

REACTR keeps its root focused on GitHub discovery, the primary user entry
point, and a small number of deliberately retained compatibility/configuration
files. Detailed guides, runtime manifests, development dependencies, and
implementation scripts live in their owning directories.

## Directory map

```text
.
├── README.md, LICENSE, CITATION.cff, CHANGELOG.md
├── CONTRIBUTING.md, SECURITY.md
├── Snakefile                 # legacy combined-workflow entry point
├── config.yaml               # legacy config consumed by compatibility entry points
├── setup.sh                  # compatibility wrapper -> scripts/setup.sh
├── .github/                  # workflows and repository automation
├── .test/                    # catalog working directory and deterministic smoke-test fixture
├── bin/                      # validation, parsing, provenance, and safety utilities
├── benchmarks/               # benchmark protocol and measured result records
├── config/                   # catalog-facing config, schema-adjacent guidance
├── containers/               # Docker and Apptainer recipes
├── dev/
│   └── requirements-dev.txt  # pinned Python test/development dependencies
├── docs/                     # user, developer, methods, operations and manuscript guides
│   └── manuscript/           # journal-neutral article, evidence matrix, generated evidence and supplements
├── modules/                  # main analysis rules
├── LoadDatasets_modules/     # dataset acquisition and preparation rules
├── profiles/                 # local and Slurm profile templates
├── scripts/
│   ├── setup.sh              # installer implementation
│   ├── MainPipeline.smk      # compatibility stage entry point
│   └── LoadDatasets.smk      # compatibility stage entry point
├── tests/                    # offline tests and synthetic fixtures
├── study/                    # frozen study manifests, analysis scripts and compact result evidence
└── workflow/
    ├── Snakefile             # recommended Workflow Catalog entry point
    ├── envs/
    │   ├── controller.yaml   # dependencies for Snakemake run: blocks
    │   ├── sequence.yaml
    │   ├── annotation.yaml
    │   ├── phylogeny.yaml
    │   └── crispr.yaml       # focused shell-rule environments
    └── schemas/              # workflow configuration schema
```

## Root file classification

| Root file or group | Classification | Reason |
| --- | --- | --- |
| `README.md` | GitHub-standard metadata and user entry point | Repository landing page and navigation to `docs/README.md`. |
| `LICENSE`, `CITATION.cff`, `CHANGELOG.md` | GitHub-standard metadata | License, citation, and release history belong at the conventional root paths. |
| `CONTRIBUTING.md`, `SECURITY.md` | Community/developer entry points | GitHub discovers contribution guidance and security policy at the root. |
| `Snakefile` | Compatibility entry point | Preserves historical combined-workflow invocations while `workflow/Snakefile` is recommended. |
| `config.yaml` | Compatibility configuration | Still consumed by the root Snakefile and stage-specific loader; keep synchronized with `config/config.yaml`. |
| `setup.sh` | Compatibility entry point | Keeps the simple documented install command; implementation is in `scripts/setup.sh`. |
| `.gitignore`, `.dockerignore`, `.snakemake-workflow-catalog.yml`, `pytest.ini` | Top-level project configuration | Tooling expects or benefits from these conventional root-level settings. |

The hidden `.test/` directory is intentional: Snakemake uses it as a clean working directory for Workflow Catalog rulegraph checks and as the location of a tiny deterministic fixture. Its `config.yaml` is a catalog/test fixture, not a production environment manifest. Python test fixtures and tests remain under `tests/`.

`LoadDatasets_modules/` is also intentional rather than a duplicate of `modules/`: it contains the data-acquisition and preparation rules still included by the compatibility root `Snakefile` and `scripts/LoadDatasets.smk`. Do not move or remove it without first migrating those entry points and their regression tests.

There are no runtime or development dependency manifests at the root.
The controller environment is `workflow/envs/controller.yaml`; development
dependencies are `dev/requirements-dev.txt`. Detailed operational and
technical guides live under `docs/`.

## Root-level policy

- **GitHub-standard metadata stays at root:** `README.md`, `LICENSE`,
  `CITATION.cff`, `CHANGELOG.md`, `CONTRIBUTING.md`, and `SECURITY.md`.
- **User entry point:** `README.md` links to the documentation index at
  `docs/README.md`.
- **Compatibility entry points:** root `Snakefile`, `config.yaml`, and
  `setup.sh` remain intentionally small or stable. Existing commands and
  third-party scripts may still invoke them. The root `Snakefile` and
  stage-specific compatibility entry points continue to read root
  `config.yaml`; keep it synchronized with `config/config.yaml`.
- **Recommended workflow:** new runs should use `workflow/Snakefile` and
  `config/config.yaml`. The root workflow/config pair is retained for
  compatibility; it is not the preferred place to introduce new workflow
  behavior.
- **Installer:** `scripts/setup.sh` owns setup logic. The root `setup.sh`
  wrapper preserves the documented `bash setup.sh` command.
- **Environment manifests:** the controller manifest and focused rule
  environments are grouped under `workflow/envs/`. Development dependencies
  are separate in `dev/requirements-dev.txt`; do not add a duplicate root
  manifest.
- **Detailed documentation:** installation, troubleshooting, methods,
  validation, release, operations, and manuscript materials belong under `docs/`.
  The Heredity Computer Note and evidence package live in
  `docs/manuscript/` (the earlier research-article draft is retained as an archive);
  supplementary outputs and raw study evidence live under
  `study/results/` and in the linked durable GitHub Releases. Add new guides to
  `docs/README.md`.

## Compatibility and migration

No legacy entry point is removed by this layout change. The root Snakefile and
root configuration remain available because current stage-specific entry
points use them. The root setup command remains available as a wrapper. New
documentation and automation should target the canonical paths above; any
future removal of compatibility files requires a separate migration with
updated consumers and an announced deprecation period.
