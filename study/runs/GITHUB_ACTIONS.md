# GitHub Actions execution of the pinned study

The full Arabidopsis-rice workflow is deliberately **manual**. It is not run on
pushes or pull requests.

1. Open **Actions → Execute pinned Arabidopsis-rice study → Run workflow**.
2. Select the intended branch (normally `main`).
3. Check **Confirm execution of the full biological workflow** and start it.
   The workflow uses four cores and may run for several hours (up to six hours).
4. Follow the Actions run for setup, validation, execution, and archive status.

The job verifies the committed study manifest's SHA-256 values for the config
inputs and confirms the fixed assembly accessions and OrthoDB v11.0 before
starting. It installs the REACTR Conda controller and rule environments, then
calls:

```bash
python study/scripts/execute_full_study.py --cores 4
```

The workflow preserves the timestamped run directory, stdout/stderr logs,
quick-validation report, Conda environment exports, tool versions, and runner
resource snapshots. It creates a GitHub Release named
`reactr-study-run-<run-id>-<attempt>`; the compressed archive is split into
assets no larger than 1500 MB to remain below GitHub's per-asset upload limit.
The release is the durable record. The Actions artifact is only a 90-day
convenience copy.

A failed, blocked, or interrupted execution is archived with its observed
status; it is never labelled as a completed biological run. Re-running the
workflow creates a separate release for the new attempt.
