#!/usr/bin/env python3
"""Repeatable REACTR benchmark runner with process-tree RSS/CPU sampling."""
import argparse,csv,hashlib,json,os,platform,re,socket,subprocess,sys,threading,time
from datetime import datetime,timezone
from pathlib import Path
import psutil
ROOT=Path(__file__).resolve().parents[1]
FIELDS=["workflow_revision","workload","scale","cache_state","replicate","target_accession","base_accession","target_genome_bytes","base_genome_bytes","query_count","query_residues","host","cpu_model","cores","ram_bytes","os","python","snakemake","wall_seconds","cpu_hours","peak_rss_mib","disk_bytes","job_count","exit_status","started_at","command","stdout_log","stderr_log"]
def sha(path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def sample(root):
 ps=[root]
 try:ps+=root.children(recursive=True)
 except (psutil.NoSuchProcess,psutil.AccessDenied):pass
 rss=cpu=0
 for p in ps:
  try:
   m=p.memory_info();t=p.cpu_times();rss+=m.rss;cpu+=t.user+t.system
  except (psutil.NoSuchProcess,psutil.AccessDenied,psutil.ZombieProcess):pass
 return rss,cpu
def fs_context(path):
 st=os.statvfs(path)
 return {"path":str(path.resolve()),"total_bytes":st.f_blocks*st.f_frsize,"free_bytes":st.f_bavail*st.f_frsize,"device":str(os.stat(path).st_dev)}
def run(cmd,out):
 peak=[0,0.0];stop=threading.Event();start=time.monotonic()
 with (out/"stdout.log").open("w") as so,(out/"stderr.log").open("w") as se:
  p=subprocess.Popen(cmd,cwd=ROOT,env=os.environ.copy(),stdout=so,stderr=se,text=True);root=psutil.Process(p.pid)
  def poll():
   while not stop.is_set():
    r,c=sample(root);peak[0]=max(peak[0],r);peak[1]=max(peak[1],c);stop.wait(.2)
  th=threading.Thread(target=poll,daemon=True);th.start();code=p.wait();wall=time.monotonic()-start;stop.set();th.join()
  r,c=sample(root);peak[0]=max(peak[0],r);peak[1]=max(peak[1],c)
 logs=(out/"stderr.log").read_text(errors="replace")+"\n"+(out/"stdout.log").read_text(errors="replace")
 jobs=len(re.findall(r"^\s*\[?\d+ of \d+\]?\s+steps?\s+\(\d+\)",logs,re.M)) or len(re.findall(r"^rule\s+[^:]+:",logs,re.M))
 return {"wall_seconds":round(wall,3),"cpu_hours":round(peak[1]/3600,6),"peak_rss_mib":round(peak[0]/1048576,3),"job_count":jobs,"exit_status":code,"stdout_log":str((out/"stdout.log").relative_to(ROOT)),"stderr_log":str((out/"stderr.log").relative_to(ROOT))}
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument("--manifest",type=Path,required=True);p.add_argument("--output",type=Path,default=ROOT/"benchmark-results");p.add_argument("--workload",action="append");p.add_argument("--replicates",type=int,default=3);p.add_argument("--cache-state",choices=["cold","warm","unspecified"],default="unspecified");p.add_argument("--dry-run",action="store_true");a=p.parse_args()
 if a.replicates<1:p.error("--replicates must be >=1")
 mf=a.manifest.resolve();data=json.loads(mf.read_text());base=mf.parent;ws=[w for w in data["workloads"] if not a.workload or w["id"] in a.workload]
 if not ws or (a.workload and {w["id"] for w in ws}!=set(a.workload)):p.error("Unknown workload ID")
 if a.dry_run:
  for w in ws:print(w["id"],w["scale"],w.get("status")," ".join(w["command"]))
  return 0
 a.output.mkdir(parents=True,exist_ok=True);jp=a.output/"measurements.jsonl";cp=a.output/"measurements.csv";records=[]
 try:rev=subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"],text=True).strip()
 except (OSError,subprocess.CalledProcessError):rev="unavailable"
 env={"workflow_revision":rev,"host":socket.gethostname(),"cpu_model":platform.processor() or "unknown","cores":psutil.cpu_count(),"ram_bytes":psutil.virtual_memory().total,"os":platform.platform(),"python":platform.python_version(),"filesystem":fs_context(a.output)}
 try:env["snakemake"]=subprocess.check_output(["snakemake","--version"],text=True,stderr=subprocess.STDOUT).strip()
 except (OSError,subprocess.CalledProcessError):env["snakemake"]="unavailable"
 for w in ws:
  if w.get("status")!="ready":raise ValueError(f"{w['id']} blocked: {w.get('reason','inputs not approved')}")
  inputs={}
  for name,item in w.get("inputs",{}).items():
   f=(base/item["path"]).resolve()
   if not f.is_file() or not item.get("sha256") or sha(f).lower()!=item["sha256"].lower():raise ValueError(f"Missing input or SHA-256 mismatch: {name}")
   inputs[name]={"path":str(f),"bytes":f.stat().st_size,"sha256":sha(f)}
  for n in range(1,a.replicates+1):
   rid=f"{w['id']}-{a.cache_state}-r{n:02d}";out=a.output/rid
   if out.exists():raise FileExistsError(f"Refusing to overwrite {out}")
   out.mkdir(parents=True);cmd=[x.format(repo=str(ROOT),output_dir=str(out.resolve())) for x in w["command"]]
   row={**env,"workload":w["id"],"scale":w["scale"],"cache_state":a.cache_state,"replicate":n,"target_accession":w.get("target_accession",""),"base_accession":w.get("base_accession",""),"target_genome_bytes":w.get("target_genome_bytes",""),"base_genome_bytes":w.get("base_genome_bytes",""),"query_count":w.get("query_count",""),"query_residues":w.get("query_residues",""),"inputs":inputs,"config":w.get("config",{}),"command":cmd,"started_at":datetime.now(timezone.utc).isoformat()}
   row.update(run(cmd,out));row["disk_bytes"]=sum(x.stat().st_size for x in out.rglob("*") if x.is_file() and not x.is_symlink());row["output_dir"]=str(out);row["completed_at"]=datetime.now(timezone.utc).isoformat();records.append(row)
   with jp.open("a") as f:f.write(json.dumps(row,sort_keys=True)+"\n")
   if row["exit_status"]:print(f"FAILED {rid}",file=sys.stderr)
 with cp.open("a",newline="") as f:
  wr=csv.DictWriter(f,fieldnames=FIELDS)
  if f.tell()==0:wr.writeheader()
  wr.writerows({k:r.get(k,"") for k in FIELDS} for r in records)
 failed=sum(r["exit_status"]!=0 for r in records);print(f"Recorded {len(records)} runs; {failed} failed. {jp} {cp}");return 1 if failed else 0
if __name__=="__main__":
 try:raise SystemExit(main())
 except (ValueError,OSError,KeyError,json.JSONDecodeError) as e:print(f"benchmark error: {e}",file=sys.stderr);raise SystemExit(2)
