import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "study" / "scripts" / "plot_publication_evidence.py"
METRICS = (
    ROOT / "study" / "results" / "publication_evidence" / "run20"
    / "orthology" / "per_group_metrics.tsv"
)


def test_publication_evidence_plot_renders_all_twenty_groups(tmp_path):
    output_dir = tmp_path / "plots"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--per-group-metrics",
            str(METRICS),
            "--output-dir",
            str(output_dir),
        ],
        check=True,
        cwd=ROOT,
    )

    figure = output_dir / "orthodb_per_group_f1.svg"
    root = ET.parse(figure).getroot()
    namespace = {"svg": "http://www.w3.org/2000/svg"}
    bars = [
        item
        for item in root.findall(".//svg:rect", namespace)
        if item.get("height") == "17"
    ]
    assert len(bars) == 20
    assert "OrthoDB v11 pilot concordance by family" in "".join(
        root.itertext()
    )


def test_publication_evidence_plot_rejects_wrong_group_count(tmp_path):
    bad_metrics = tmp_path / "metrics.tsv"
    bad_metrics.write_text("family_id\tf1\nfamily-a\t0.5\n", encoding="utf-8")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--per-group-metrics",
            str(bad_metrics),
            "--output-dir",
            str(tmp_path / "plots"),
        ],
        capture_output=True,
        text=True,
        cwd=ROOT,
    )
    assert result.returncode != 0
    assert "Expected 20 evaluated groups" in result.stderr
