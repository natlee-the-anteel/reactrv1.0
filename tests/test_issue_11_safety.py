from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_hmmer_inputs_are_filtered_to_a_private_temporary_fasta():
    source = (ROOT / "modules" / "04_hmmer.smk").read_text()
    assert 'fasta=config["secondary_query"]' in source
    assert "NamedTemporaryFile" in source
    assert "os.remove(input.fasta)" not in source
    assert "SeqIO.write(valid, temp_fasta, \"fasta\")" in source


def test_hmmer_status_distinguishes_all_terminal_outcomes():
    source = (ROOT / "modules" / "04_hmmer.smk").read_text()
    for status in ('"success"', '"no_hit"', '"skipped"', '"failed"'):
        assert status in source
    assert 'skipped=config["hmmer_skip"]' in source


def test_domain_checkpoint_owns_its_output_directory_without_sweeping_files():
    source = (ROOT / "modules" / "04_hmmer.smk").read_text()
    assert 'domains=directory("output/{query}/hmmer/domain_fastas")' in source
    assert "os.remove(f)" not in source
    assert 'os.remove(os.path.join(domain_dir, fname))' not in source
