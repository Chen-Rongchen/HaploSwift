"""Extract workloads and stage timings from accepted Melanoma runs."""
import json
import re
import subprocess
from datetime import datetime
from zoneinfo import ZoneInfo

from benchmark import HERE, RECORDS, accept, accepted, arm_path, effect, execute, frozen_inputs, read, require, table


def stages(dest, peak):
    text=(dest/"numbat/log.txt").read_text()
    rows=[]
    round_id=0
    for stamp,msg in re.findall(r"^INFO \[([^\]]+)\] (.+)$",text,re.M):
        when=datetime.fromisoformat(stamp).replace(tzinfo=ZoneInfo("Asia/Shanghai")).timestamp()
        if re.fullmatch(r"Iteration [12]",msg):round_id=int(msg[-1])
        rows.append((round_id,when,msg))
    latest=lambda prefix:[(i,s) for i,t,s in rows if t<=peak and s.startswith(prefix)]
    prev=latest(("Iteration ","Running HMMs","Evaluating CNV per cell","All cells succeeded","Building phylogeny",
                 "Using UPGMA tree as seed","Using NJ tree as seed","Testing for multi-allelic","Expanding allelic states","opt_move","Found "))
    last_round,last_marker=prev[-1] if prev else (0,"Initialization")
    result=[]
    for i in (1,2):
        rr=[(t,s) for j,t,s in rows if j==i]
        def first(pattern):
            return next((t for t,s in rr if re.search(pattern,s)),None)
        start=first(r"^Building phylogeny")
        winner=first(r"Using .* tree as seed")
        exp=first(r"^Evaluating CNV per cell")
        exp_end=first(r"^All cells succeeded")
        clone=first(r"^Found .*normal cells")
        result.append(dict(round=i,expression_window_s=exp_end-exp if exp_end is not None and exp is not None else "",
            seed_window_s=winner-start if winner is not None and start is not None else "",
            seed_selection_to_normal_calls_s=clone-winner if clone is not None and winner is not None else ""))
    return last_round,last_marker,result

def rscript(script, *args):
    subprocess.run(["Rscript", "--vanilla", HERE / script, *args], check=True)


def execute_scaling(args, formal_schedule):
    archive = args.output.resolve()
    scale = archive / "nested_scaling"
    subsets = scale / "inputs"
    scale.mkdir(exist_ok=True)
    schedule = read(RECORDS / "scaling_schedule.tsv")
    # Take prefixes of the barcode order from the formal Melanoma 10K input.
    full = args.frozen_inputs["Melanoma_10K"]["cells"].parent
    rscript("subsets.R", full, subsets)
    args.frozen_inputs.update(frozen_inputs(subsets, "scaling_inputs.tsv"))
    for item in schedule:
        execute(item, scale / "formal", args.frozen_inputs, *args.execution)
    original = [(archive / "formal", item) for item in formal_schedule if item["sample"] == "Melanoma_10K"]
    small = [(scale / "formal", item) for item in schedule]
    summarize_scaling(original + small, scale)


def summarize_archive(origin, output, formal_schedule):
    original = [(origin / "formal", item) for item in formal_schedule if item["sample"] == "Melanoma_10K"]
    small = [(origin / "nested_scaling/formal", item) for item in read(RECORDS / "scaling_schedule.tsv")]
    summarize_scaling(original + small, output / "nested_scaling")


def summarize_scaling(arm_schedule, output):
    arms, stage_rows = [], []
    output.mkdir(parents=True, exist_ok=True)
    for folder, item in arm_schedule:
        dest = arm_path(folder, item)
        endpoint = dest / "endpoint.json"
        if endpoint.is_file():
            # The original scaling queue recorded endpoint.json before the per-arm file manifests.
            m = json.loads(endpoint.read_text())
            require(m["two_rounds_complete"], f"Incomplete archive endpoint for {dest.name}")
            m = accept(dest, item, m)
        else:
            m = accepted(dest, item)
        n = 10000 if item["sample"] == "Melanoma_10K" else int(item["sample"].rsplit("_", 1)[1])
        keys = dict(cells=n, pair=int(item["pair"]), method=item["method"])
        workload = output / f"{dest.name}_workload.tsv"
        rscript("workload.R", dest / "numbat", workload)
        peak_round, peak_marker, timings = stages(dest, float(m["peak_epoch"]))
        for w, t in zip(read(workload), timings, strict=True):
            require(int(w["round"]) == t["round"] and all(val != "" for val in t.values()),
                    f"Incomplete stage timing for {dest.name}")
            stage_rows.append(keys | w | t)
        arms.append(dict(**keys, complete=True, wall_s=m["wall_sec"],
                         peak_pss_gib=int(m["peak_pss_kib"])/2**20,
                         cgroup_peak_gb=m["cgroup_peak_bytes"]/1e9,
                         peak_round=peak_round, peak_preceding_log=peak_marker))
    grouped = {(a["cells"], a["pair"], a["method"]): dict(
        wall_sec=a["wall_s"], peak_pss_kib=a["peak_pss_gib"], cgroup_peak_bytes=a["cgroup_peak_gb"]
    ) for a in arms}
    pairs = [dict(cells=n, pair=i, **effect(grouped[n, i, "official"], grouped[n, i, "fixed"]))
             for n, i in sorted({(a["cells"], a["pair"]) for a in arms})]
    table(output / "arms.tsv", arms)
    table(output / "stages.tsv", stage_rows)
    table(output / "paired_scaling.tsv", pairs)
