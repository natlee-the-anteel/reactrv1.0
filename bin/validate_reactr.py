#!/usr/bin/env python3
"""Offline one-command validation for REACTR; not a test of biological validity."""
from __future__ import annotations
import argparse, hashlib, importlib.metadata, json, platform, shutil, subprocess, sys, time, uuid
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATUSES = {"PASS", "FAIL", "WARN", "SKIP"}

def version(name):
    try: return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError: return None

def git(root, *args):
    try:
        p = subprocess.run(["git", *args], cwd=root, text=True, capture_output=True, timeout=10, check=True)
        return p.stdout.strip()
    except (OSError, subprocess.SubprocessError): return None

def digest(root):
    paths = [root/"config.yaml", root/"config/config.yaml"]
    if not all(p.is_file() for p in paths): return None
    h = hashlib.sha256()
    for p in paths:
        h.update(p.relative_to(root).as_posix().encode()+b"\0"+p.read_bytes()+b"\0")
    return h.hexdigest()

def validate_report(report):
    if not isinstance(report, dict): raise ValueError("report must be an object")
    if report.get("schema_version") != "1.0": raise ValueError("unsupported schema_version")
    if report.get("overall_status") not in STATUSES: raise ValueError("invalid overall_status")
    if not isinstance(report.get("checks"), list): raise ValueError("checks must be a list")
    for i, c in enumerate(report["checks"]):
        if not isinstance(c, dict) or c.get("status") not in STATUSES:
            raise ValueError(f"checks[{i}] is malformed")
        if not isinstance(c.get("name"), str) or not c["name"] or not isinstance(c.get("required"), bool):
            raise ValueError(f"checks[{i}] has invalid name or required flag")

class Runner:
    def __init__(self, root, out, profile):
        self.root, self.out, self.profile = root.resolve(), out.resolve(), profile
        commit = git(self.root, "rev-parse", "HEAD")
        inside = git(self.root, "rev-parse", "--is-inside-work-tree")
        self.repository = {
            "commit": commit,
            "branch": git(self.root, "branch", "--show-current"),
            "working_tree_dirty": bool(git(self.root, "status", "--porcelain")) if inside else None,
        }
        self.out.mkdir(parents=True, exist_ok=False)
        self.log = (self.out/"validation.log").open("w", encoding="utf-8")
        self.checks = []
    def record(self, name, status, message="", duration=0, required=True, log_file=None):
        if status not in STATUSES: raise ValueError("invalid status")
        c = {"name":name,"status":status,"required":required,"duration_seconds":round(duration,3),
             "message":message,"log_file":log_file}
        self.checks.append(c)
        self.log.write(f"[{datetime.now(timezone.utc).isoformat()}] {status} {name}: {message}\n")
        self.log.flush()
    def command(self, name, cmd, timeout=300, required=True):
        start=time.monotonic(); logname=name.lower().replace(" ","_")+".log"
        try:
            p=subprocess.run(cmd,cwd=self.root,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                             timeout=timeout,check=False)
            (self.out/logname).write_text(p.stdout or "",encoding="utf-8")
            status="PASS" if p.returncode==0 else "FAIL"
            msg=f"exit code {p.returncode}"+(f"; see {logname}" if p.returncode else "")
        except FileNotFoundError as e:
            status="FAIL" if required else "SKIP"
            msg=f"executable unavailable: {e.filename}"
            (self.out/logname).write_text(str(e),encoding="utf-8")
        except subprocess.TimeoutExpired as e:
            output=e.stdout or ""
            if isinstance(output,bytes): output=output.decode(errors="replace")
            (self.out/logname).write_text(output+f"\nTimed out after {timeout}s\n",encoding="utf-8")
            status,msg="FAIL",f"timeout after {timeout}s; see {logname}"
        except OSError as e:
            (self.out/logname).write_text(str(e),encoding="utf-8")
            status,msg="FAIL",str(e)
        self.record(name,status,msg,time.monotonic()-start,required,logname)
        return status=="PASS"
    def reports(self, started, elapsed):
        counts={s:sum(c["status"]==s for c in self.checks) for s in STATUSES}
        failed=any(c["required"] and c["status"] in ("FAIL","SKIP") for c in self.checks)
        overall="FAIL" if failed else ("WARN" if counts["WARN"] else "PASS")
        commit=self.repository["commit"]
        dirty=self.repository["working_tree_dirty"]
        report={"schema_version":"1.0","project":"REACTR","profile":self.profile,"overall_status":overall,
          "started_at":started,"completed_at":datetime.now(timezone.utc).isoformat(),
          "duration_seconds":round(elapsed,3),"repository":{"commit":commit,"branch":git(self.root,"branch","--show-current"),
          "working_tree_dirty":dirty},"configuration_sha256":digest(self.root),
          "environment":{"python":sys.version.split()[0],"platform":platform.platform(),
          "tools":{"pytest":version("pytest"),"snakemake":version("snakemake"),"PyYAML":version("PyYAML"),"ruff":version("ruff")}},
          "checks":self.checks,"counts":counts,
          "fixture_identifiers":[".test/fixture/data/sequences.tsv","tests/fixtures/offline/sequences.tsv"],
          "interpretation":{"validated":["software correctness","workflow fixture execution","output structure"],
          "not_validated":["biological validity","independent reference agreement","large-scale performance"]}}
        validate_report(report)
        (self.out/"validation_report.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")
        with (self.out/"validation_results.tsv").open("w",encoding="utf-8") as handle:
            handle.write("check\tstatus\trequired\tduration_seconds\tmessage\tlog_file\n")
            for check in self.checks:
                fields=[check["name"],check["status"],str(check["required"]),str(check["duration_seconds"]),
                        check["message"].replace("\t"," ").replace("\n"," "),check["log_file"] or ""]
                handle.write("\t".join(fields)+"\n")
        lines=["# REACTR validation report","",f"- Overall: **{overall}**",f"- Profile: {self.profile}",
          f"- Started: {started}",f"- Duration: {elapsed:.2f}s",f"- Commit: {commit or 'unavailable'}",
          f"- Working tree dirty: {dirty}",f"- Configuration SHA-256: {report['configuration_sha256'] or 'unavailable'}",
          "","## Summary","","| Status | Count |","|---|---:|"]
        lines += [f"| {s} | {counts[s]} |" for s in ("PASS","FAIL","WARN","SKIP")]
        lines += ["","## Checks","","| Check | Status | Required | Seconds | Details |","|---|---|---:|---:|---|"]
        for c in self.checks:
            detail=c["message"].replace("|","\\|").replace("\n"," ")
            if c["log_file"]: detail+=f" (log: {c['log_file']})"
            lines.append(f"| {c['name']} | {c['status']} | {c['required']} | {c['duration_seconds']:.3f} | {detail} |")
        lines += ["","## Scientific interpretation","",
          "A passing quick profile validates software checks and deterministic workflow fixtures only. "
          "It does not establish biological validity or agreement with independent biological reference data.",
          "","Full execution log: validation.log",""]
        (self.out/"validation_report.md").write_text("\n".join(lines),encoding="utf-8")
        return report

def run_quick(r):
    py=sys.executable
    if version("ruff"):
        r.command("Ruff lint", [py,"-m","ruff","check","--select","E4,E7,E9,F","bin/config_validation.py","tests/test_offline_regressions.py"])
        r.command("Ruff formatting", [py,"-m","ruff","format","--check","tests/test_offline_regressions.py"])
    else:
        r.record("Ruff lint","WARN","ruff not installed; install dev/requirements-dev.txt")
        r.record("Ruff formatting","WARN","ruff not installed; install dev/requirements-dev.txt")
    r.command("Python syntax compilation",[py,"-m","compileall","-q","bin","tests"])
    if version("pytest"): r.command("Pytest suite",[py,"-m","pytest","-q"],timeout=600)
    else: r.record("Pytest suite","FAIL","pytest missing; install dev/requirements-dev.txt")
    if version("PyYAML"):
        code=("from pathlib import Path; import sys,yaml; sys.path.insert(0,'bin'); "
          "from config_validation import validate_user_config; "
          "a=yaml.safe_load(Path('config.yaml').read_text()); b=yaml.safe_load(Path('config/config.yaml').read_text()); "
          "assert a==b,'config copies differ'; validate_user_config(a); validate_user_config(b)")
        r.command("Configuration validation",[py,"-c",code])
    else: r.record("Configuration validation","FAIL","PyYAML missing; install dev/requirements-dev.txt")
    if shutil.which("snakemake"):
        r.command("Snakemake catalog rulegraph",["snakemake","-s","workflow/Snakefile","-c","1","-d",".test","--forceall","--rulegraph"],180)
        ok=r.command("Deterministic workflow fixture",["snakemake","-s",".test/fixture/Snakefile","-c","1","-d",".test/fixture","--forceall"],180)
        out=r.root/".test/fixture/results/summary.txt"
        r.record("Fixture output integrity","PASS" if ok and out.is_file() and out.read_text().strip()=="2" else "FAIL",
                 "expected two synthetic records" if ok and out.is_file() and out.read_text().strip()=="2" else "fixture summary missing or incorrect")
        work=r.out/"offline-work"; work.mkdir()
        fixture=r.root/"tests/fixtures/offline"
        ok=r.command("Independent offline workflow fixture",["snakemake","--snakefile",str(fixture/"Snakefile"),
          "--directory",str(work),"--config",f"fixture_root={fixture}","--cores","1","--printshellcmds"],180)
        result=work/"results/fixture-summary.txt"
        r.record("Offline fixture output integrity","PASS" if ok and result.is_file() and result.stat().st_size else "FAIL",
                 "non-empty fixture summary" if ok and result.is_file() and result.stat().st_size else "fixture summary missing or empty")
    else:
        for name in ("Snakemake catalog rulegraph","Deterministic workflow fixture","Independent offline workflow fixture"):
            r.record(name,"FAIL","Snakemake missing; install dev/requirements-dev.txt")
        for name in ("Fixture output integrity","Offline fixture output integrity"):
            r.record(name,"SKIP","workflow engine unavailable")

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profile",choices=["quick"],default="quick")
    p.add_argument("--output-dir",type=Path,default=ROOT/"validation-results")
    p.add_argument("--repo-root",type=Path,default=ROOT,help=argparse.SUPPRESS)
    a=p.parse_args(argv); root=a.repo_root.resolve()
    started=datetime.now(timezone.utc).isoformat(); t=time.monotonic()
    out=a.output_dir.resolve()/(datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid.uuid4().hex[:8])
    r=Runner(root,out,a.profile)
    try:
        r.log.write(f"REACTR profile={a.profile} root={root}\n"); r.log.flush()
        run_quick(r); report=r.reports(started,time.monotonic()-t)
        print(f"Overall: {report['overall_status']}\nReports: {out}\nCounts: {report['counts']}")
        return 0 if report["overall_status"]=="PASS" else 1
    except Exception as e:
        r.record("Validation runner","FAIL",f"{type(e).__name__}: {e}")
        report=r.reports(started,time.monotonic()-t)
        print(f"Overall: {report['overall_status']}; diagnostics: {out}",file=sys.stderr)
        return 1
    finally: r.log.close()

if __name__=="__main__": raise SystemExit(main())
