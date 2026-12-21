import json
from pathlib import Path
from run_provenance import build_manifest, sha256_file, write_manifest

def test_checksum_and_stable_fields(tmp_path):
    f=tmp_path/"genome.fna"; f.write_text(">x\nACGT\n")
    assert sha256_file(f) == "a0c8300d20406634656296e963816d90c63d8e08d74d477ec7cfcb514e013140"
    a=build_manifest(group="base", taxid=3702, accession="GCA_000001735.2",
                     files={"genome":f}, config={"api_token":"dont-show","threads":4},
                     workflow_sha="abc", generated_at="fixed")
    b=build_manifest(group="base", taxid=3702, accession="GCA_000001735.2",
                     files={"genome":f}, config={"api_token":"dont-show","threads":4},
                     workflow_sha="abc", generated_at="fixed")
    assert a == b
    assert a["configuration"]["api_token"] == "<redacted>"
    assert "dont-show" not in json.dumps(a)
    assert a["inputs"]["genome"]["bytes"] == f.stat().st_size

def test_write_manifest_is_json(tmp_path):
    f=tmp_path/"input"; f.write_text("fixture")
    out=tmp_path/"nested"/"provenance_manifest.json"
    write_manifest(out, group="target", taxid=1, accession="GCA_1.1",
                   files={"input":f}, config={}, workflow_sha="abc", generated_at="fixed")
    assert json.loads(out.read_text())["schema_version"] == "1.0.0"
