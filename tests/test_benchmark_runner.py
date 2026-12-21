import json,subprocess,sys,importlib.util
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def test_manifest_declares_three_blocked_scales():
 data=json.loads((ROOT/"benchmarks/workloads.json").read_text())
 assert [w["scale"] for w in data["workloads"]]==["small","medium","large"]
 assert all(w["status"]=="blocked" and not w["inputs"] for w in data["workloads"])
def test_dry_run_lists_blocked_workloads():
 r=subprocess.run([sys.executable,str(ROOT/"bin/benchmark_reactr.py"),"--manifest",str(ROOT/"benchmarks/workloads.json"),"--dry-run"],capture_output=True,text=True)
 assert r.returncode==0 and "small" in r.stdout and "blocked" in r.stdout
def test_process_tree_metrics(tmp_path):
 spec=importlib.util.spec_from_file_location("bench",ROOT/"bin/benchmark_reactr.py")
 mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
 r=mod.run([sys.executable,"-c","import subprocess,sys;subprocess.run([sys.executable,'-c','sum(range(100000))'])"],tmp_path)
 assert r["exit_status"]==0 and r["peak_rss_mib"]>0 and r["wall_seconds"]>=0 and r["cpu_hours"]>=0
