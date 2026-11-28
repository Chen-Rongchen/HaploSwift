"""Run the command in an isolated cgroup and record process-tree PSS and cgroup memory."""
import csv
import json
import os
import subprocess
import sys
import threading
import time
import traceback
from pathlib import Path

dest = Path(sys.argv[1])
execution = json.loads((dest / "execution.json").read_text())
cg = Path("/sys/fs/cgroup") / Path("/proc/self/cgroup").read_text().strip().split("::")[1].lstrip("/")
if (cg/"memory.max").read_text().strip() != "193273528320" or (cg/"memory.swap.max").read_text().strip() != "0":
    raise RuntimeError("Expected a fresh 180 GiB cgroup with swap disabled")
if os.sched_getaffinity(0) != set(execution["cpus"]):
    raise RuntimeError("The process CPU affinity differs from the requested CPUs")
env = {key: value for key, value in os.environ.items() if not key.startswith(("R_LIBS", "HAPLOSWIFT_", "HS_"))}
env.update(execution["env"])
cmd, wd, item = execution["argv"], execution["cwd"], execution["schedule"]

def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def cpu():
    return int(dict(line.split() for line in (cg/"cpu.stat").read_text().splitlines())["usage_usec"])
def sample_tree(stop, failures):
    try:
        with (dest/"memory.tsv").open("w", buffering=1) as f,(dest/"processes.tsv").open("w", buffering=1) as procs:
            f.write("epoch\tpss_kib\tprocesses\tworkers\tworker_uss_sum_kib\tworker_uss_max_kib\tcgroup_current_bytes\tcgroup_peak_bytes\n")
            procs.write("epoch\tpid\tppid\tname\tpss_kib\tuss_kib\n")
            tick=time.monotonic()
            while not stop.is_set():
                stamp=f"{time.time():.3f}"
                entries={}
                for pid in map(int,(cg/"cgroup.procs").read_text().split()):
                    if pid==os.getpid(): continue
                    p=Path("/proc")/str(pid)
                    try:
                        stat=(p/"stat").read_text().rsplit(")",1)[1].split()
                        name=(p/"comm").read_text().strip()
                        mem={k:int(rest.split()[0]) for k,rest in (s.split(":",1) for s in (p/"smaps_rollup").read_text().splitlines()[1:])}
                    except (FileNotFoundError,ProcessLookupError,PermissionError):
                        continue
                    entries[pid]=(int(stat[1]),name,mem["Pss"],mem["Private_Clean"]+mem["Private_Dirty"])
                workers=[u for parent,name,pss,u in entries.values() if name=="R" and entries.get(parent,(None,None))[1]=="R"]
                for pid,(parent,name,pss,uss) in entries.items():
                    procs.write(f"{stamp}\t{pid}\t{parent}\t{name}\t{pss}\t{uss}\n")
                vals=(stamp,sum(x[2] for x in entries.values()),len(entries),len(workers),sum(workers),max(workers,default=0),
                      (cg/"memory.current").read_text().strip(),(cg/"memory.peak").read_text().strip())
                f.write("\t".join(map(str,vals))+"\n")
                tick+=2
                stop.wait(max(0,tick-time.monotonic()))
    except Exception:
        failures.append(traceback.format_exc())
with (dest/"job.log").open("wb") as log:
    stop=threading.Event()
    failures=[]
    t0=time.monotonic()
    cpu0=cpu()
    p=subprocess.Popen(cmd,env=env,cwd=wd,stdout=log,stderr=subprocess.STDOUT)
    monitor=threading.Thread(target=sample_tree,args=(stop,failures))
    monitor.start()
    rc=p.wait()
    elapsed=time.monotonic()-t0
    cpu_sec=(cpu()-cpu0)/1e6
    peak=int((cg/"memory.peak").read_text())
    stop.set(); monitor.join()
(dest/"memory.events").write_text((cg/"memory.events").read_text())
mem=rows(dest/"memory.tsv")
best=max(mem,key=lambda r:int(r["pss_kib"]),default={})
r=dict(item,exit_code=rc,wall_sec=elapsed,cgroup_cpu_sec=cpu_sec,cgroup_peak_bytes=peak,
       peak_pss_kib=best.get("pss_kib"),peak_epoch=best.get("epoch"),samples=len(mem),
       worker_uss_max_kib=max((int(x["worker_uss_max_kib"]) for x in mem),default=0),
       worker_uss_sum_peak_kib=max((int(x["worker_uss_sum_kib"]) for x in mem),default=0),
       monitor_errors=failures)
(dest/"measurement.json").write_text(json.dumps(r,indent=2))
sys.exit(rc if rc else int(bool(failures or not mem)))
