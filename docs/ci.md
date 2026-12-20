# GitHub Actions CI

REACTR uses two CI layers so ordinary code changes get fast feedback without
reinstalling the complete bioinformatics toolchain.

## Fast validation

`Fast validation` runs on every pull request and push to `main`. It checks
the setup shell script's syntax and runs the offline pytest suite using the
small development dependency set in `requirements-dev.txt`.

## Full installation checks

The Linux and macOS installation workflows run when `setup.sh`,
`environment.yaml`, or the corresponding installation workflow changes.
They also run weekly (Monday) and can be started manually with
`workflow_dispatch`. The workflows retain the complete platform install and
macOS executable checks.

## Caches

- Conda packages are cached separately by operating system, architecture, and
  the hash of `environment.yaml`. A compatible older package cache may be
  restored after the environment file changes; Conda still resolves and installs
  the declared environment.
- Downloaded external assets (Pfam-A and its indexes, FlashFry, and compiled
  MCScanX binaries) are cached by operating system, architecture, and hashes
  of `environment.yaml` and `setup.sh`.
- The external-asset cache has an explicit `v1` epoch. Bump that epoch in both
  installation workflows when changing an upstream source in a way that should
  force a fresh download or rebuild.

GitHub caches are an optimization, not required inputs. A cache miss or eviction
must still result in a correct full installation. GitHub-hosted runner caches
are subject to repository cache size and retention limits.
