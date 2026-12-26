"""Checks for controller dependencies, shell-rule environments, and installer wiring."""

from pathlib import Path
import re
import subprocess

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_controller_contains_run_rule_runtime_dependencies() -> None:
    env = yaml.safe_load((ROOT / "workflow/envs/controller.yaml").read_text())
    deps = env["dependencies"]
    names = {str(dep).split("=")[0] for dep in deps if isinstance(dep, str)}
    assert env["name"] == "reactr"
    assert {
        "snakemake", "mamba", "python", "biopython", "pandas", "pyyaml",
        "gffutils", "bcbio-gff", "matplotlib", "blast", "hmmer", "iqtree",
        "primer3", "emboss", "muscle", "pal2nal", "ncbi-datasets-cli",
    } <= names
    assert "diamond" not in names
    assert "gmap" not in names
    pip_block = next(dep["pip"] for dep in deps if isinstance(dep, dict) and "pip" in dep)
    assert "pygenomeviz==1.6.1" in pip_block
    assert "dna-features-viewer==3.1.5" in pip_block


def test_shell_rule_environment_specs_are_pinned_and_cover_tools() -> None:
    env_dir = ROOT / "workflow" / "envs"
    expected = {"sequence.yaml", "annotation.yaml", "phylogeny.yaml", "crispr.yaml"}
    assert expected <= {path.name for path in env_dir.glob("*.yaml")}
    parsed = {path.stem: yaml.safe_load(path.read_text()) for path in env_dir.glob("*.yaml") if path.name in expected}
    for env in parsed.values():
        assert env["dependencies"]
        assert all(isinstance(dep, str) and "=" in dep for dep in env["dependencies"])
    seq = {str(dep).split("=")[0] for dep in parsed["sequence"]["dependencies"]}
    ann = {str(dep).split("=")[0] for dep in parsed["annotation"]["dependencies"]}
    phy = {str(dep).split("=")[0] for dep in parsed["phylogeny"]["dependencies"]}
    crispr = {str(dep).split("=")[0] for dep in parsed["crispr"]["dependencies"]}
    assert {"blast", "bedtools", "samtools", "hmmer", "diamond", "gffread"} <= seq
    assert {"gmap", "emboss", "primer3", "meme", "bedtools"} <= ann
    assert {"muscle", "kakscalculator2", "trimal"} <= phy
    assert {"openjdk", "blast"} <= crispr


def test_run_rules_stay_in_controller_and_shell_rules_use_conda() -> None:
    rule_envs = {
        "modules/02_query_filtering.smk": {"blastp_base": "sequence"},
        "modules/04_hmmer.smk": {"run_hmmer": "sequence"},
        "modules/05_alignment_phylo.smk": {"msa_per_domain": "phylogeny"},
        "modules/06_domain_analysis.smk": {"meme_per_domain": "annotation"},
        "modules/07_annotation.smk": {
            "extract_selected_genes": "annotation",
            "meme_promoters": "annotation",
        },
        "modules/08_gmap.smk": {"gmap_per_domain": "annotation"},
        "modules/09_primers.smk": {"primersearch": "annotation"},
        "modules/10_conservation.smk": {"calculate_kaks": "phylogeny"},
        "modules/12_crispr.smk": {"discover_and_score_grna": "crispr"},
        "LoadDatasets_modules/02_gff_processing.smk": {
            "filter_gff": "sequence", "gff_to_bed": "sequence", "merge_gff": "sequence",
        },
        "LoadDatasets_modules/03_annotation_db.smk": {"samtools_index": "sequence"},
        "LoadDatasets_modules/05_proteome_prep.smk": {"make_proteome_db": "sequence"},
        "LoadDatasets_modules/06_alignment.smk": {
            "diamond_make_db": "sequence",
            "diamond_self_blastp": "sequence",
            "diamond_target_vs_base": "sequence",
            "diamond_base_vs_target": "sequence",
            "combine_blast": "sequence",
        },
        "LoadDatasets_modules/08_indexing.smk": {
            "gmap_build_db": "annotation", "flashfry_index": "crispr",
        },
    }
    for relative_path, expected_rules in rule_envs.items():
        source = (ROOT / relative_path).read_text()
        blocks = re.split(r"(?=^(?:rule|checkpoint) [A-Za-z0-9_]+:)", source, flags=re.MULTILINE)
        seen = set()
        for block in blocks:
            match = re.match(r"(?:rule|checkpoint) ([A-Za-z0-9_]+):", block)
            if not match:
                continue
            name = match.group(1)
            seen.add(name)
            has_run = re.search(r"^    run:", block, re.MULTILINE) is not None
            conda = re.search(r'^    conda: "\.\./workflow/envs/([a-z]+)\.yaml"$', block, re.MULTILINE)
            if has_run:
                assert conda is None, f"{relative_path}:{name} run: code must use controller dependencies"
            elif name in expected_rules:
                assert conda is not None, f"{relative_path}:{name} shell rule needs a Conda environment"
                assert conda.group(1) == expected_rules[name]
        assert set(expected_rules) <= seen


def test_installer_bootstraps_conda_and_creates_rule_envs() -> None:
    script = (ROOT / "scripts" / "setup.sh").read_text()
    wrapper = (ROOT / "setup.sh").read_text()
    assert "scripts/setup.sh" in wrapper
    assert "Miniforge3-" in script
    assert "Miniforge3-installer.sh" in script
    assert '"$CONDA_EXE" env update' in script
    assert 'PFAM_VERSION="39.0"' in script
    assert "md5_checksums" in script
    assert "ftp.funet.fi/pub/mirrors/ftp.sanger.ac.uk" in script
    assert "--retry 5" in script
    assert "--retry-all-errors" in script
    assert "--retry-delay 10" in script
    assert "--connect-timeout 30" in script
    assert "curl_args+=(--continue-at -)" in script
    assert 'download_pfam_file "Pfam-A.hmm.gz" "$TMP_GZ" "1"' in script
    assert 'rm -f "$destination"' in script
    assert 'MC_COMMIT="80282092163088f1315e5bc9d45707771f30287d"' in script
    assert "FlashFry/releases/download/1.15/" in script
    assert "PFAM_INDEXES=" in script
    assert '"$PFAM_HMM" -nt "$index"' in script
    assert "skipping hmmpress" in script
    assert "--conda-create-envs-only" in script
    assert '>> "$HOME/.bashrc"' not in script
    assert '>> "$HOME/.zshrc"' not in script


def test_mcscanx_build_marker_uses_a_real_newline(tmp_path: Path) -> None:
    script = (ROOT / "scripts" / "setup.sh").read_text()
    marker_lines = [
        line.strip()
        for line in script.splitlines()
        if line.strip().startswith("printf '")
        and '"$MC_BUILD_ID"' in line
        and '"$MC_BUILD_MARKER.tmp"' in line
    ]
    assert len(marker_lines) == 1, "installer must write the MCScanX build marker atomically"
    format_string = marker_lines[0].split("'", 2)[1]

    build_id = "80282092163088f1315e5bc9d45707771f30287d:dag-score-vector-bounds-v1"
    marker = tmp_path / "MCScanX.buildinfo"
    completed = subprocess.run(
        [
            "bash",
            "-c",
            'printf "$1" "$2" > "$3"; test "$(cat "$3")" = "$2"',
            "bash",
            format_string,
            build_id,
            str(marker),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert marker.read_bytes() == (build_id + "\n").encode("utf-8")


def test_development_and_runtime_snakemake_versions_match() -> None:
    runtime = yaml.safe_load((ROOT / "workflow/envs/controller.yaml").read_text())
    runtime_version = next(str(dep).split("=", 1)[1] for dep in runtime["dependencies"] if str(dep).startswith("snakemake="))
    dev_version = next(line.split("==", 1)[1] for line in (ROOT / "dev/requirements-dev.txt").read_text().splitlines() if line.startswith("snakemake=="))
    assert dev_version == runtime_version

def test_gmap_mapping_waits_for_the_target_genome_index() -> None:
    mapping_source = (ROOT / "modules" / "08_gmap.smk").read_text()
    mapping_rule = mapping_source.split("rule gmap_per_domain:", 1)[1]
    assert 'gmap_index=config["gmap_marker"]' in mapping_rule

    indexing_source = (ROOT / "LoadDatasets_modules" / "08_indexing.smk").read_text()
    indexing_rule = indexing_source.split("rule gmap_build_db:", 1)[1].split("rule flashfry_index:", 1)[0]
    assert 'done = config["gmap_marker"]' in indexing_rule

def test_selected_gene_extraction_accepts_empty_gmap_results() -> None:
    source = (ROOT / "modules" / "07_annotation.smk").read_text()
    rule = source.split("rule extract_selected_genes:", 1)[1].split("rule extract_promoters:", 1)[0]
    assert "awk -F'Name='" in rule
    assert 'grep "Name="' not in rule
    assert 'sort -u > {output.txt}' in rule


def test_case_study_runtime_manifest_uses_controller_python() -> None:
    workflow = (ROOT / ".github" / "workflows" / "test-linux-full-pipeline.yml").read_text()
    manifest_step = workflow.split(
        "      - name: Build case-study checksum manifest", 1
    )[1].split("      - name: Upload DELLA case-study", 1)[0]
    assert "runtime_versions_path = provenance / \"runtime-versions.txt\"" in manifest_step
    assert '"python": controller_python' in manifest_step
    assert '"controller_python": controller_python' in manifest_step
    assert '"manifest_generator_python": platform.python_version()' in manifest_step
    assert '"python": platform.python_version()' not in manifest_step
    assert '"runtime_versions_sha256": sha256(runtime_versions_path)' in manifest_step


def test_case_study_runtime_probe_reads_meme_from_annotation_environment() -> None:
    workflow = (ROOT / ".github" / "workflows" / "test-linux-full-pipeline.yml").read_text()
    runtime_step = workflow.split(
        "      - name: Record installed runtime versions", 1
    )[1].split("      - name: Check available disk space", 1)[0]
    assert "find .snakemake/conda" in runtime_step
    assert "-path '*/bin/meme' -executable" in runtime_step
    assert 'conda list --prefix "$annotation_prefix" --json meme' in runtime_step
    assert "MEME (annotation rule environment)" in runtime_step
    assert 'echo "MEME: $(meme --version' not in runtime_step


def test_della_preflight_push_filters_track_analysis_inputs_not_readme() -> None:
    workflow = (ROOT / ".github" / "workflows" / "della-assembly-preflight.yml").read_text()
    paths = workflow.split("    paths:", 1)[1].split("  workflow_dispatch:", 1)[0]
    expected = {
        ".github/workflows/della-assembly-preflight.yml",
        ".github/workflows/test-linux-full-pipeline.yml",
        "LoadDatasets.smk",
        "LoadDatasets_modules/**/*.smk",
        "modules/**/*.smk",
        "scripts/**/*.smk",
        "scripts/**/*.py",
        "bin/**/*.py",
        "workflow/envs/*.yaml",
        "setup.sh",
        "scripts/setup.sh",
    }
    for path in expected:
        assert f"      - {path}" in paths
    assert "study/case_studies/vaccinium_darrowii_della/README.md" not in paths
