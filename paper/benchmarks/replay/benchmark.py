"""Replay the frozen schedule and summarize accepted benchmark arms."""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import uuid

HERE = Path(__file__).resolve().parent
RECORDS = HERE.parent / "records"
MEASURES = ("wall_sec", "peak_pss_kib", "cgroup_peak_bytes")
FIELDS = ("sequence", "sample", "pair", "method", "exit_code", "wall_sec", "core_wall_sec",
          "peak_pss_kib", "cgroup_peak_bytes", "cgroup_cpu_sec", "worker_uss_max_kib",
          "worker_uss_sum_peak_kib", "samples", "peak_epoch")
SIZES = {"TNBC1": 1097, "SNU601": 5854, "Melanoma_10K": 10000}


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def publish(path, value):
    pending = path.with_suffix(path.suffix + ".new")
    pending.write_text(value)
    pending.replace(path)


def table(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(".new")
    with pending.open("w") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(path)


def arm_path(root, item):
    return root / "runs" / f"{int(item['sequence']):02}_{item['sample']}_{item['method']}"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def accept(dest, item, measurement):
    """Verify both rounds, cell counts and resource records against the benchmark contract."""
    require(all(str(measurement[key]) == item[key] for key in ("sequence", "sample", "pair", "method")),
            f"Measurement and schedule disagree for {dest.name}")
    require(measurement["exit_code"] == 0 and not measurement["monitor_errors"]
            and "oom_kill 0" in (dest / "memory.events").read_text().splitlines(),
            f"Failed execution or measurement for {dest.name}")
    require(all(math.isfinite(float(measurement[k])) and float(measurement[k]) > 0 for k in MEASURES),
            f"Invalid measurement for {dest.name}")
    numbat = dest / "numbat"
    names = [f"{name}_{i}.tsv" for i in (1, 2) for name in
             ("exp_post", "allele_post", "joint_post", "clone_post", "segs_consensus")]
    names += [f"{name}_{i}.rds" for i in (1, 2) for name in ("treeNJ", "treeUPGMA", "treeML", "tree_final")]
    names += ["bulk_clones_final.tsv.gz", "numbat_result.rds"]
    require(all((numbat / name).is_file() and (numbat / name).stat().st_size > 0 for name in names),
            f"Incomplete two-round output for {dest.name}")
    sample = item["sample"]
    n_cells = SIZES[sample] if sample in SIZES else int(sample.rsplit("_", 1)[1])
    require(int(read(dest / "profile/input_qc.tsv")[0]["n_cells"]) == n_cells,
            f"Unexpected number of cells in {dest.name}")
    log = (numbat / "log.txt").read_text()
    winners = re.findall(r"Using (.+?) tree as seed", log)
    require(all(f"Iteration {i}" in log for i in (1, 2)) and len(winners) == 2,
            f"Missing two rounds of seed selection for {dest.name}")
    measurement["core_wall_sec"] = float(read(dest / "profile/proc_time.tsv")[0]["elapsed_sec"])
    measurement["seed_winners"] = winners
    return measurement


def accepted(dest, item):
    subprocess.run(["sha256sum", "--check", "--strict", "--quiet", "outputs.sha256"], cwd=dest, check=True)
    return accept(dest, item, json.loads((dest / "accepted.json").read_text()))


def effect(official, fixed):
    return {
        "speedup": official["wall_sec"] / fixed["wall_sec"],
        "pss_reduction": 1 - fixed["peak_pss_kib"] / official["peak_pss_kib"],
        "cgroup_reduction": 1 - fixed["cgroup_peak_bytes"] / official["cgroup_peak_bytes"],
    }


def results(runs, counts):
    all_pairs, summaries = [], []
    for sample, n in counts.items():
        arms = {(int(row["pair"]), row["method"]): {k: float(row[k]) for k in MEASURES}
                for row in runs if row["sample"] == sample}
        medians = {}
        summary = {"sample": sample, "n_pairs": n}
        for method in ("official", "fixed"):
            medians[method] = {}
            for key in MEASURES:
                values = [arms[i, method][key] for i in range(1, n + 1)]
                medians[method][key] = statistics.median(values)
                summary[f"{method}_{key}_median"] = medians[method][key]
                if key != "cgroup_peak_bytes":
                    metric = "wall" if key == "wall_sec" else "pss"
                    summary[f"{method}_{metric}_cv"] = statistics.stdev(values) / statistics.mean(values)
        all_pairs += [dict(sample=sample, pair=i, **effect(arms[i, "official"], arms[i, "fixed"]))
                      for i in range(1, n + 1)]
        summary.update({f"median_{key}": val for key, val in effect(medians["official"], medians["fixed"]).items()})
        summaries.append(summary)
    return all_pairs, summaries


def summarize(runs, archive):
    formal = archive / "formal"
    extension = archive / "tnbc1_extension"
    original = runs[:18]
    initial_pairs, three = results(original, dict.fromkeys(SIZES, 3))
    cv_fields = ("official_wall_cv", "official_pss_cv", "fixed_wall_cv", "fixed_pss_cv")
    initial_fields = ("sample", "median_speedup", "median_pss_reduction", "median_cgroup_reduction", *cv_fields)
    initial = []
    for row in three:
        speedups = [pair["speedup"] for pair in initial_pairs if pair["sample"] == row["sample"]]
        extend_to_five = max(row[key] for key in cv_fields) > 0.05 or min(speedups) < 1 < max(speedups)
        initial.append(dict({key: row[key] for key in initial_fields}, extend_to_five=extend_to_five))
    pairs, final = results(runs, {"TNBC1": 5, "SNU601": 3, "Melanoma_10K": 3})
    table(formal / "summary.tsv", original)
    table(formal / "three_pair_results.tsv", initial)
    table(extension / "summary.tsv", runs)
    table(extension / "final_results.tsv", final)
    table(extension / "pair_effects.tsv", pairs)
    paths = ("../formal/summary.tsv", "summary.tsv", "final_results.tsv")
    publish(extension / "accepted.sha256", "".join(f"{sha(extension / path)}  {path}\n" for path in paths))


def execute(item, root, inputs, fixed, official, cpus, numa, memory_python):
    dest = arm_path(root, item)
    if (dest / "accepted.json").exists():
        return accepted(dest, item)
    dest.mkdir(parents=True)
    method, sample = item["method"], item["sample"]
    cells, counts, alleles = (inputs[sample][kind] for kind in ("cells", "count_mat", "df_allele"))
    env = {"TZ": "Asia/Shanghai"}
    if method == "fixed":
        cfg = dest / "input.yaml"
        cfg.write_text(f"sample_id: {sample}\nengine: fixed_v02\ninput:\n  mode: infer\n"
                       f"  count_rds: {counts}\n  allele_rds: {alleles}\n  cells: {cells}\n"
                       "resources:\n  threads: 16\nseed: 1\n"
                       f"output:\n  directory: {dest}\n")
        command = ["pixi", "run", "haploswift", "infer", "--config", str(cfg)]
        wd = fixed
    else:
        lib = str(official / "official-lib")
        env.update(R_LIBS_USER=lib, R_LIBS=lib)
        command = list(map(str, ("pixi", "run", "Rscript", "--vanilla", HERE / "official.R",
                                 official / "preflight/official_functions.tsv", cells, counts, alleles, dest)))
        wd = official
    launch = dict(cpus=cpus, env=env, argv=command, cwd=str(wd), schedule=item)
    publish(dest / "execution.json", json.dumps(launch, indent=2))
    command = ["systemd-run", "--user", "--wait", "--collect", f"--unit=haploswift-replay-{uuid.uuid4().hex[:12]}",
               "-p", "MemoryMax=180G", "-p", "MemorySwapMax=0", f"--setenv=PATH={os.environ['PATH']}",
               "numactl", f"--membind={numa}", "--physcpubind=" + ",".join(map(str, cpus)),
               memory_python, str(HERE / "measure.py"), str(dest)]
    print(f"Running {dest.name}", flush=True)
    with (dest / "service.log").open("w") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    m = accept(dest, item, json.loads((dest / "measurement.json").read_text()))
    files = sorted(path for path in (dest / "numbat").iterdir() if path.is_file())
    publish(dest / "outputs.sha256", "".join(f"{sha(path)}  {path.relative_to(dest)}\n" for path in files))
    publish(dest / "accepted.json", json.dumps(m, indent=2))
    return m


def digests(root, manifest):
    subprocess.run(["sha256sum", "--check", "--strict", "--quiet", manifest], cwd=root, check=True)


def frozen_inputs(root, manifest):
    inputs = {}
    for row in read(RECORDS / manifest):
        path = root / row["path"]
        require(path.stat().st_size == int(row["size_bytes"]) and sha(path) == row["sha256"],
                f"Input hash mismatch: {row['path']}")
        inputs.setdefault(row["sample"], {})[row["role"]] = path
    return inputs


def formal(args, schedule):
    archive = args.output.resolve()
    root = archive / "formal"
    extension = archive / "tnbc1_extension/formal"
    if args.action == "summarize":
        origin = args.archive.resolve()
        arms = [(origin / ("formal" if i < 18 else "tnbc1_extension/formal"), item)
                for i, item in enumerate(schedule)]
        runs = [accepted(arm_path(folder, item), item) for folder, item in arms]
    else:
        source, official, frozen = [p.resolve() for p in (args.source, args.official, args.inputs)]
        digests(source, HERE / "SOURCE_FILES_SHA256SUMS")
        digests(official, HERE / "OFFICIAL_ENVIRONMENT_SHA256SUMS")
        inputs = frozen_inputs(frozen, "inputs.tsv")
        cpus = list(range(args.first_cpu, args.first_cpu + 16))
        args.execution = (source, official, cpus, args.numa, sys.executable)
        args.frozen_inputs = inputs
        runs = [execute(item, root, inputs, *args.execution) for item in schedule[:18]]
        if args.scaling:
            from scaling import execute_scaling
            execute_scaling(args, schedule)
        runs.extend(execute(item, extension, inputs, *args.execution) for item in schedule[18:])
    records = [{key: row[key] for key in FIELDS} for row in runs]
    summarize(records, archive)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    for action in ("run", "summarize"):
        command = sub.add_parser(action)
        command.add_argument("--output", type=Path, required=True)
        if action == "run":
            for name in ("source", "official", "inputs"):
                command.add_argument(f"--{name}", type=Path, required=True)
            command.add_argument("--first-cpu", type=int, default=16)
            command.add_argument("--numa", type=int, default=0)
        else:
            command.add_argument("--archive", type=Path, required=True)
        command.add_argument("--scaling", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        schedule = read(RECORDS / "schedule.tsv")
        formal(args, schedule)
        if args.action == "summarize" and args.scaling:
            from scaling import summarize_archive
            summarize_archive(args.archive, args.output, schedule)


if __name__ == "__main__":
    main()
