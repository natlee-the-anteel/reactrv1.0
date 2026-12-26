# Reproducible containers

REACTR provides both an OCI/Docker image and an Apptainer definition. Both
recipes use the same pinned micromamba base-image manifest and install the
versioned packages in `workflow/envs/controller.yaml` plus the pinned offline-validation
tools in `dev/requirements-dev.txt`. The image contains REACTR code and software,
not research datasets or optional/restricted tools.

## Build an OCI image

From the repository root:

```bash
docker build -f containers/Dockerfile -t reactr:local .
```

Run the offline validation profile against the checked-out source tree:

```bash
mkdir -p validation-results
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -v "$PWD:/workspace" \
  -v "$PWD/validation-results:/validation-results" \
  -w /workspace \
  reactr:local \
  python bin/validate_reactr.py --profile quick --output-dir /validation-results
```

This profile uses only checked-in synthetic fixtures. It does not download
NCBI genomes or Pfam and does not run a production biological analysis. The
bind-mounted checkout must be writable for Snakemake's local fixture/cache
files; the validation report directory must also be writable.

## EMBOSS CLI scope in distributed images

The OCI and Apptainer recipes retain EMBOSS command-line tools used by REACTR, including `primersearch`, but remove the unused `share/EMBOSS/jemboss` Java client directory from both the active Conda environment and extracted Conda package-cache directories after the environment is installed. This cache cleanup is required because SBOM scanners also inspect `/opt/conda/pkgs`, not just `/opt/conda/envs/reactr`. REACTR calls the Primersearch CLI; it does not invoke JEMBOSS or its bundled JavaMail client. This keeps the published images from carrying unrelated legacy Java archives with separate Sun binary-license conditions. Native Conda installations created by `setup.sh` continue to use the unmodified EMBOSS package from the configured Conda channel; that upstream package has its own license/notice obligations. See [the license review](optional_tools_and_licenses.md) for the component-level assessment.

## Build and run with Apptainer/Singularity

On a Linux host with Apptainer installed:

```bash
apptainer build reactr.sif containers/reactr.def
apptainer run --bind "$PWD:/workspace" --pwd /workspace reactr.sif \
  python bin/validate_reactr.py --profile quick --output-dir /workspace/validation-results
```

Building from a Docker/OCI bootstrap source may require network access and
privilege or a site-configured remote builder. Running the resulting SIF is
suitable for common HPC environments. SingularityCE can use the same
definition-file format; follow the site's supported build/runtime policy.

## Published images and provenance

The container workflow builds and smoke-tests pull requests. Pushes to
`main` publish `ghcr.io/natlee-the-anteel/reactrv1.0:sha-<commit>`; version
tags (`v*`) additionally publish the corresponding version tag. The
`sha-<commit>` tag maps directly to the exact source commit used by the
workflow. On non-PR builds, the workflow records the immutable digest
(`ghcr.io/OWNER/REPO@sha256:...`), prints it in the Actions job summary,
smoke-tests the image by digest, and uploads `image-digest.json` as a
`reactr-container-digest-<commit>` artifact retained for 90 days. Copy the exact
image reference and source commit into the durable release package. PR builds
only build/load and smoke-test an image; they do not publish a final digest.

For each pushed image, the workflow also scans that exact digest with Syft through the official Anchore SBOM Action and uploads SPDX JSON and CycloneDX JSON artifacts named `reactr-sbom-spdx-<commit>` and `reactr-sbom-cyclonedx-<commit>`, each retained for 90 days. These inventories cover packages detected in the OCI image (the controller environment and validation dependencies); they do not inventory optional tools and external databases downloaded separately by setup.sh. Preserve both SBOM files alongside the semantic release and complete the separate license/attribution review before describing redistribution as cleared.

The base image is pinned by OCI manifest digest in both recipes. Direct
runtime dependencies are exact-version pins in `workflow/envs/controller.yaml`, and
development/validation dependencies are pinned in `dev/requirements-dev.txt`.
Conda channels can change package availability; for bit-for-bit rebuilds,
retain the built OCI digest or SIF and archive the resolved package metadata
with the release. Do not describe a rebuild from mutable upstream package
repositories as bit-identical unless the resolved package artifacts are also
locked.

## Data, licenses, mounts, and resources

No NCBI assemblies, Pfam/HMM database, FlashFry, MCScanX, or DeepLoc2 assets
are copied into the image. Production runs must provision external inputs and
databases separately, cite their exact releases, and bind-mount them readably.
DeepLoc2 remains excluded because access/licensing is separate. Third-party
software installed from Conda retains its own license terms; the repository's
MIT license does not supersede them. Review
[optional tools and licenses](optional_tools_and_licenses.md).

For production use, mount the repository, input/reference data, and writable
output plus Snakemake/Conda caches explicitly. Example HPC invocation:

```bash
apptainer exec \
  --bind "$PWD:/work:rw,$SCRATCH/reactr-data:/data:ro,$SCRATCH/reactr-cache:/cache:rw" \
  --pwd /work \
  reactr.sif \
  snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba \
    --cores 8 --resources mem_mb=32000
```

Set site-appropriate `SNAKEMAKE_CONDA_PREFIX`, `CONDA_ENVS_PATH`, and
temporary-directory variables to writable high-capacity storage. The
illustrative 32-GiB resource cap is a scheduler setting, not a measured REACTR
requirement; select resources for the actual dataset and cluster policy.

## macOS and Windows

The OCI image can be used on macOS through Docker Desktop or another OCI
runtime. Apptainer is primarily a Linux/HPC route and is not presented as a
native macOS installation method. On Windows, use WSL2 with Docker Desktop or
the documented Linux setup. Native setup remains available through
`bash setup.sh`; see [installation](installation.md).
