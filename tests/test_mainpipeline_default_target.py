"""Regression tests for the full MainPipeline default target and CI invocation."""

from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]


def test_mainpipeline_all_is_declared_as_the_default_target() -> None:
    """A plain MainPipeline invocation must execute the aggregation DAG."""
    snakefile = (ROOT / "scripts" / "MainPipeline.smk").read_text(encoding="utf-8")
    match = re.search(
        r"(?ms)^rule all:\n(?P<body>.*?)(?=^rule [A-Za-z_][A-Za-z0-9_]*:\n|\\Z)",
        snakefile,
    )
    assert match is not None, "MainPipeline.smk must define rule all"
    assert re.search(r"(?m)^    default_target:\\s*True\\s*$", match.group("body")), (
        "rule all must be explicitly marked as the default target; it is not the "
        "first rule in MainPipeline.smk"
    )


def test_full_della_ci_requests_all_in_both_mainpipeline_passes() -> None:
    """The integration workflow must not silently run only the first rule."""
    workflow = (
        ROOT / ".github" / "workflows" / "test-linux-full-pipeline.yml"
    ).read_text(encoding="utf-8")
    commands = re.findall(
        r"(?m)^\\s+snakemake -s scripts/MainPipeline\\.smk .*?$", workflow
    )
    assert len(commands) == 2, "Expected separate execute and idempotence passes"
    assert all(re.search(r"\\ball$", command) for command in commands), (
        "Both MainPipeline passes must explicitly request the all target"
    )


def test_full_della_ci_asserts_representative_analysis_outputs() -> None:
    """A successful job must produce real DELLA query outputs, not QC alone."""
    workflow = (
        ROOT / ".github" / "workflows" / "test-linux-full-pipeline.yml"
    ).read_text(encoding="utf-8")
    expected = (
        "test -s output/DELLA/.setup_done",
        "test -s output/DELLA/true_query.fasta",
        "test -f output/DELLA/blast/base_blastp.tsv",
        "test -f output/DELLA/blast/target_blastp.tsv",
        "test -f output/DELLA/hmmer/hmmer_scan.txt",
        "test -f output/DELLA/hmmer/domains/.done",
        "test -f output/DELLA/.domain_analysis_done",
        "test -f output/DELLA/.pair_analysis_done",
    )
    for command in expected:
        assert command in workflow, f"Missing post-run output assertion: {command}"
