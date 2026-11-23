#!/usr/bin/env python3
"""Run the checkpointed FASTQ-to-CNV pipeline and record stage timings."""
import argparse
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import time
import tomllib
from datetime import datetime
from pathlib import Path

def _find_root():
    """Repository root: env override, else two levels above this file."""
    env = os.environ.get("HAPLOSWIFT_ROOT")
    if env:
        return os.path.abspath(env)
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


ROOT = _find_root()
STAGES = ["starsolo", "bamindex", "pileup", "vcfprep", "phase", "allele",
          "convert", "infer", "export", "figures"]


def log(msg):
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


def no_cnv_note(path):
    if path and path.is_file():
        result = json.loads(path.read_text())
        if result["status"] == "NO_CNV":
            return f"{result['reason']}: {result['message']}"
    return None


def md5_of(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sample_tree(pid, outdir, fast=0.2, slow=0.6):
    """Start the process-tree memory sampler."""
    os.makedirs(outdir, exist_ok=True)
    script = os.path.join(ROOT, "analysis/scripts/p3_sample.py")
    p = subprocess.Popen([sys.executable, script, str(pid), outdir,
                          str(fast), str(slow)],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return p


def summarize_pss(outdir):
    """Calculate the maximum and 90th percentile process-tree PSS."""
    f = os.path.join(outdir, "slow_pss.tsv")
    if not os.path.exists(f):
        return None, None
    agg = {}
    with open(f) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if "pss_kb" not in hdr or "ts" not in hdr:
            return None, None
        ip, it = hdr.index("pss_kb"), hdr.index("ts")
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if len(x) <= max(ip, it):
                continue
            try:
                agg[x[it]] = agg.get(x[it], 0) + int(x[ip])
            except ValueError:
                pass
    if not agg:
        return None, None
    v = sorted(a / 1048576.0 for a in agg.values())
    return max(v), v[int(0.9 * (len(v) - 1))]


def write_bench(rows, outdir):
    path = os.path.join(outdir, "benchmark.tsv")
    cols = ["stage", "status", "wall_s", "user_s", "sys_s", "maxrss_mb",
            "tree_pss_max_gib", "tree_pss_p90_gib", "note"]
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    return path


def resolve_star(cfg):
    """Resolve the STAR binary without assuming any fixed install path.

    Use the configured executable, the STAR environment variable, or PATH.
    """
    cand = cfg.get("star_binary") or os.environ.get("STAR", "")
    if cand and os.path.exists(cand):
        return cand
    found = shutil.which("STAR")
    if found:
        return found
    return ""


def file_state(path):
    info = os.stat(path)
    return path, info.st_size, info.st_mtime_ns


def seed_from(src, dst, label):
    """Link existing pileup, phasing and allele products into this run."""
    src = os.path.abspath(src)
    dst = os.path.abspath(dst)
    linked = []
    pairs = [
        (os.path.join(src, "pileup"), os.path.join(dst, "pileup")),
        (os.path.join(src, "phasing"), os.path.join(dst, "phasing")),
        (os.path.join(src, f"{label}_allele_counts.tsv.gz"),
         os.path.join(dst, f"{label}_allele_counts.tsv.gz")),
    ]
    for s_, d_ in pairs:
        if not os.path.exists(s_):
            continue
        if os.path.exists(d_):
            continue
        os.makedirs(os.path.dirname(d_) or dst, exist_ok=True)
        os.symlink(s_, d_)
        linked.append(os.path.basename(d_))
    return linked


class Pipeline:
    def __init__(self, cfg, force=False, only=None, dry=False, seed=None):
        self.cfg = cfg
        self.force = force
        self.only = only
        self.dry = dry
        self.outdir = cfg["outdir"]
        self.label = cfg["label"]
        self.cfg.setdefault("starsolo_outdir", os.path.join(self.outdir, "starsolo"))
        self.rows = []
        os.makedirs(self.outdir, exist_ok=True)
        self.seed = seed
        if seed:
            got = seed_from(seed, self.outdir, self.label)
            log(f"seeded from {seed}: {got if got else '(nothing new)'}")

    def inference_inputs(self):
        paths = []
        for key, filename in (("count_rds", "count_mat.rds"), ("allele_rds", "df_allele.rds")):
            converted = os.path.join(self.outdir, "inputs", filename)
            paths.append(self.cfg.get(key) or (converted if os.path.isfile(converted) else ""))
        return paths

    def spec(self, stage):
        c, od, lb = self.cfg, self.outdir, self.label
        pixi = c.get("rscript", "pixi run Rscript")
        # Find BAM and barcodes in the current STARsolo output when omitted.
        c = dict(c)
        if not c.get("bam") or not c.get("barcodes"):
            solo = c.get("starsolo_outdir", "")
            bam_guess = os.path.join(solo, "Aligned.sortedByCoord.out.bam")
            bar_guess = ""
            for sub in ("Gene/filtered/barcodes.tsv", "Solo.out/Gene/filtered/barcodes.tsv"):
                p_ = os.path.join(solo, sub)
                if os.path.exists(p_):
                    bar_guess = p_; break
            if not c.get("bam") and os.path.exists(bam_guess):
                c["bam"] = bam_guess
            if not c.get("barcodes") and bar_guess:
                c["barcodes"] = bar_guess
        patched = os.path.join(ROOT, "analysis/patches/p4_eagle/pileup_and_phase_eagle.R")

        if stage == "starsolo":
            star = resolve_star(c)
            if not star:
                return None, ("STAR binary not found: set star_binary, $STAR, or "
                              "pixi.toml [activation.env].STAR")
            out = c["starsolo_outdir"]
            scratch = c.get("star_tmpdir") or os.path.join(out, "_STARtmp")
            return {
                "cmd": [star, "--runThreadN", str(c["threads"]),
                        "--runMode", "alignReads",
                        "--genomeDir", c["star_index"],
                        "--readFilesIn", c["fastq_r2"], c["fastq_r1"],
                        "--readFilesCommand", "zcat",
                        "--soloType", "CB_UMI_Simple",
                        "--soloCBwhitelist", c["barcode_whitelist"],
                        "--soloCBstart", "1", "--soloCBlen", str(c.get("solo_cb_len", 16)),
                        "--soloUMIstart", str(c.get("solo_umi_start", 17)), "--soloUMIlen", str(c.get("solo_umi_len", 12)),
                        "--soloBarcodeReadLength", "0",
                        "--soloFeatures", "Gene",
                        "--soloStrand", "Forward",
                        "--soloCellFilter", "EmptyDrops_CR",
                        "--soloUMIfiltering", "MultiGeneUMI",
                        "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts",
                        "--outSAMtype", "BAM", "SortedByCoordinate",
                        "--outSAMattributes", *str(c.get("out_sam_attributes", "NH CB UB")).split(),
                        "--limitBAMsortRAM", str(c.get("bamsort_ram", 60000000000)),
                        "--outTmpDir", scratch,
                        "--outFileNamePrefix", out + "/"],
                "outputs": [os.path.join(out, "Aligned.sortedByCoord.out.bam")],
                "nofile": int(c.get("star_nofile", 65536)),
                "scratch": scratch,
            }, None

        if stage == "bamindex":
            bam = c.get("bam", "")
            if not bam:
                solo = c.get("starsolo_outdir", "")
                bam = os.path.join(solo, "Aligned.sortedByCoord.out.bam")
            if not os.path.exists(bam):
                return None, "bamindex: the STARsolo BAM is missing"
            return {
                "cmd": [c.get("samtools", os.path.join(os.path.dirname(c["cellsnp"]), "samtools")),
                        "index", "-@", str(c.get("index_threads", 4)), bam],
                "outputs": [bam + ".bai"],
                "note_skip_if": bam + ".bai",
            }, None

        if stage == "pileup":
            inputs = {}
            if c.get("input_mode") == "bam":
                paths = [c["bam"], c["barcodes"], c["expression_rds"]]
                missing = [path for path in paths if not os.path.isfile(path)]
                if missing:
                    return None, f"BAM 入口找不到输入文件：{', '.join(missing)}"
                stem = os.path.splitext(c["bam"])[0]
                index = next((p for p in (c["bam"] + ".bai", stem + ".bai", c["bam"] + ".csi", stem + ".csi")
                              if os.path.isfile(p)), None)
                if index is None:
                    return None, "BAM 入口需要与 BAM 同目录的 BAI 或 CSI 索引"
                inputs["bam_inputs"] = [file_state(path) for path in (c["bam"], index, c["barcodes"])]
            out = os.path.join(od, "pileup")
            os.makedirs(os.path.join(out, self.label), exist_ok=True)
            from hs_reference_check import check_reference_consistency
            ref_err = check_reference_consistency(c)
            if ref_err:
                return None, ref_err
            access = "-T" if str(c.get("cellsnp_mode", "T")).upper() == "T" else "-R"
            return {
                "cmd": [c["cellsnp"], "-s", c["bam"], "-b", c["barcodes"],
                        "-O", os.path.join(out, self.label),
                        access, c["snp_vcf"], "-p", str(c["threads"]),
                        "--minMAF", "0", "--minCOUNT", "2",
                        "--UMItag", c.get("umitag", "UB"),
                        "--cellTAG", c.get("celltag", "CB")],
                "checkpoint_inputs": inputs,
                "outputs": [os.path.join(out, self.label, "cellSNP.base.vcf"),
                            os.path.join(out, self.label, "cellSNP.tag.AD.mtx"),
                            os.path.join(out, self.label, "cellSNP.tag.DP.mtx")],
            }, None

        if stage == "vcfprep":
            os.makedirs(os.path.join(od, "phasing"), exist_ok=True)
            return {
                "cmd": pixi.split() + [os.path.join(ROOT, "analysis/scripts/hs_vcfprep.R"),
                                       patched, od, self.label],
                "outputs": [os.path.join(od, "phasing", f"{self.label}_chr{c_}.vcf.gz")
                            for c_ in (1, 22)],
            }, None

        if stage == "phase":
            return {
                "cmd": pixi.split() + [os.path.join(ROOT, "analysis/scripts/p4_eagle_phasing.R"),
                                       patched, od, self.label, c["paneldir"], c["gmap"],
                                       c["eagle"], str(c["threads"]),
                                       str(c.get("eagle_concurrency", 6)),
                                       str(c.get("eagle_threads", 2))],
                "outputs": [os.path.join(od, "phasing", f"{self.label}_chr{c_}.phased.vcf.gz")
                            for c_ in (1, 11, 22)],
            }, None

        if stage == "allele":
            return {
                "cmd": pixi.split() + [os.path.join(ROOT, "analysis/scripts/p4_eagle_allele.R"),
                                       patched, od, self.label, c.get("genome", "hg38"), c["gmap"]],
                "outputs": [os.path.join(od, f"{self.label}_allele_counts.tsv.gz")],
            }, None

        if stage == "convert":
            count_out = os.path.join(od, "inputs", "count_mat.rds")
            allele_out = os.path.join(od, "inputs", "df_allele.rds")
            solo = c.get("starsolo_outdir", "")
            allele_tsv = os.path.join(od, f"{self.label}_allele_counts.tsv.gz")
            bam_cells = [c["cells"]] if c.get("input_mode") == "bam" else []
            inputs = {"expression_input": file_state(c["expression_rds"])} if bam_cells else {}
            return {
                "cmd": pixi.split() + [
                    os.path.join(ROOT, "analysis/scripts/hs_convert.R"),
                    self.label, od, solo, allele_tsv, count_out, allele_out,
                    c.get("gtf", ""), c.get("expression_rds", ""), *bam_cells],
                "outputs": [count_out, allele_out],
                "checkpoint_inputs": inputs,
            }, None

        if stage == "infer":
            count_rds, allele_rds = self.inference_inputs()
            if not count_rds or not allele_rds:
                return None, ("infer requires a count RDS and a phased allele RDS")
            cells_file = c.get("cells")
            if not cells_file:
                # Use the current STARsolo filtered barcodes by default.
                solo = c.get("starsolo_outdir", "")
                for sub in ("Gene/filtered/barcodes.tsv",
                            "Solo.out/Gene/filtered/barcodes.tsv"):
                    cand = os.path.join(solo, sub)
                    if os.path.exists(cand):
                        cells_file = cand
                        break
            if not cells_file:
                return None, "infer requires a cell barcode file"
            fixed = c.get("engine") == "fixed_v02"
            entry = "analysis/patches/fixed_v02/entry.R" if fixed else "analysis/scripts/run_scale_pln.R"
            return {
                "cmd": pixi.split() + [os.path.join(ROOT, entry),
                                       "--cells", cells_file,
                                       "--count_rds", count_rds,
                                       "--allele_rds", allele_rds,
                                       "--outdir", os.path.join(od, "numbat"),
                                       "--profdir", os.path.join(od, "profile"),
                                       "--ncores", str(c["threads"]),
                                       "--seed", str(c.get("seed", 1)),
                                       "--plot", "FALSE",
                                       "--backend", c.get("hmm_backend", "c1"),
                                       "--pln_fit", c.get("pln_fit", "reference")],
                "env": {**os.environ, "HAPLOSWIFT_ROOT": ROOT},
                "outputs": [os.path.join(od, "numbat", "clone_post_2.tsv")],
            }, None

        if stage == "export":
            from haploswift_checkpoint import marker_path

            count_rds, allele_rds = self.inference_inputs()
            pkg = c.get("export_dir") or os.path.join(od, "package")
            exp_dir = c.get("expression_dir", "")
            if not exp_dir and c.get("input_mode") not in {"bam", "infer"}:
                exp_dir = os.path.join(c["starsolo_outdir"], "Solo.out", "Gene", "filtered")
            nb = os.path.join(od, "numbat")
            cmd = [sys.executable, os.path.join(ROOT, "analysis/scripts/haploswift_export.py"),
                   "--sample-id", c.get("label", "sample"),
                   "--barcodes", c.get("cells") or os.path.join(exp_dir, "barcodes.tsv"),
                   "--clone-post", os.path.join(nb, "clone_post_2.tsv"),
                   "--segments", os.path.join(nb, "segs_consensus_2.tsv"),
                   "--joint-post", os.path.join(nb, "joint_post_2.tsv"),
                   "--clone-tree", os.path.join(nb, "tree_final_2.rds"),
                   "--count-rds", count_rds,
                   "--allele-rds", allele_rds]
            if exp_dir:
                cmd.extend(["--expression-dir", exp_dir])
            if allele_rds:
                cmd.extend(["--allele-rds-copy", allele_rds])
            marker = marker_path(od, "infer")
            if marker.is_file():
                cmd.extend(["--inference-checkpoint", str(marker)])
            cmd.extend(["--outdir", pkg])
            return {"cmd": cmd,
                    "checkpoint_inputs": {"count_rds": count_rds, "allele_rds": allele_rds},
                    "outputs": [os.path.join(pkg, "run", "manifest.json"),
                                os.path.join(pkg, "metadata", "cell_metadata.tsv.gz")]}, None

        if stage == "figures":
            if c.get("no_plots"):
                return None, "no_plots=true"
            pkg = c.get("export_dir") or os.path.join(od, "package")
            figures_pending = False
            # A rendered-but-unregistered package must not be treated as done.
            # Check the manifest itself, not just the checkpoint marker.
            mf = os.path.join(pkg, "run", "manifest.json")
            if os.path.exists(mf):
                try:
                    with open(mf) as fh:
                        m = json.load(fh)
                except (json.JSONDecodeError, OSError):
                    m = {}
                figures_pending = (m.get("plot_status") != "success"
                                   or not m.get("figure_provenance"))
            # plot_deliverables.R takes three POSITIONAL args, then register the
            # figures so plot_status/delivery_complete and hashes stay in sync.
            plot_cmd = [pixi.split()[0] if pixi.split() else "pixi", "run", "Rscript",
                        os.path.join(ROOT, "analysis/scripts/plot_deliverables.R"),
                        os.path.join(od, "numbat"), pkg,
                        os.path.join(pkg, "figures")]
            reg_cmd = [sys.executable,
                       os.path.join(ROOT, "analysis/scripts/register_figures.py"),
                       "--package", pkg,
                       "--numbat-dir", os.path.join(od, "numbat"),
                       "--plot-params",
                       "p_min=0.9,tree_height=2.5,clone_bar_width=0.12,"
                       "min_LLR=10,exp_limit=2"]
            # Two sequential commands, no shell. Popen takes an argv list, so
            # ["&&"] would be passed to Rscript as an argument.
            return {"cmd": plot_cmd, "followup": reg_cmd,
                    "force": figures_pending,
                    "outputs": [os.path.join(pkg, "figures", "cnv_landscape.png"),
                                os.path.join(pkg, "figures", "clone_profiles.png"),
                                os.path.join(pkg, "figures", "consensus_segments.png")]}, None

        raise ValueError(f"unknown stage {stage}")

    def run_stage(self, stage):
        spec, reason = self.spec(stage)
        if spec is None:
            skipped = self.dry or (stage == "figures" and self.cfg.get("no_plots"))
            status = "SKIPPED" if skipped else "BLOCKED"
            log(f"{stage}: {status} ({reason})")
            self.rows.append({"stage": stage, "status": status, "note": reason})
            return skipped

        missing = [o for o in spec["outputs"] if not (os.path.exists(o) and os.path.getsize(o) > 0)]
        from haploswift_checkpoint import invalidate, reusable, write_marker
        checkpoint_config = self.cfg | spec.get("checkpoint_inputs", {})
        outcome_path = Path(self.outdir, "profile", "inference_status.json") if stage == "infer" else None
        if outcome_path and not self.force and reusable(self.outdir, stage, checkpoint_config, [outcome_path]):
            note = no_cnv_note(outcome_path)
            if note:
                log(f"{stage}: NO_CNV (checkpoint; {note})")
                self.rows.append({"stage": stage, "status": "NO_CNV", "note": note})
                return True
        signed = reusable(self.outdir, stage, checkpoint_config, spec["outputs"])
        if not missing and signed and not self.force and not spec.get("force"):
            log(f"{stage}: SKIP (outputs and signature match)")
            self.rows.append({"stage": stage, "status": "skipped",
                              "note": f"{len(spec['outputs'])} outputs signed"})
            return True
        if self.dry:
            log(f"{stage}: would run -> {' '.join(spec['cmd'][:6])} ...")
            return True
        if stage == "infer" and self.cfg.get("engine") == "fixed_v02":
            for subdir in ("numbat", "profile"):
                path = os.path.join(self.outdir, subdir)
                if os.path.isdir(path) and os.listdir(path):
                    raise ValueError("固定引擎重新推断需要全新的输出目录")

        invalidate(self.outdir, stage)
        if outcome_path:
            outcome_path.unlink(missing_ok=True)

        # STAR creates its scratch directory. Remove stale STAR scratch on retries.
        if stage == "starsolo":
            scratch = spec["scratch"]
            if os.path.isdir(scratch):
                shutil.rmtree(scratch)
            os.makedirs(os.path.dirname(scratch) or ".", exist_ok=True)
            os.makedirs(self.cfg["starsolo_outdir"], exist_ok=True)

        stage_dir = os.path.join(self.outdir, "logs", stage)
        os.makedirs(stage_dir, exist_ok=True)
        logf = open(os.path.join(stage_dir, "run.log"), "w")
        inference = None
        if stage == "infer":
            implementation = self.cfg.get("engine", "standard")
            with open(os.path.join(ROOT, "pixi.toml"), "rb") as manifest:
                version = tomllib.load(manifest)["workspace"]["version"]
            inference = {
                "engine": "optimized" if implementation == "fixed_v02" else "standard",
                "implementation": implementation,
                "haploswift_version": version,
            }
            if implementation == "fixed_v02":
                inference["numbat_version"] = "1.5.2"
            logf.write(f"HaploSwift inference {json.dumps(inference)}\n")
            logf.flush()

        r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        t0 = time.time()
        popen_kw = {"env": spec["env"]} if "env" in spec else {}
        nofile = spec.get("nofile")
        if nofile:
            import resource as _res
            def _raise_nofile(_n=nofile):
                _res.setrlimit(_res.RLIMIT_NOFILE, (_n, _n))
            popen_kw["preexec_fn"] = _raise_nofile
        proc = subprocess.Popen(spec["cmd"], stdout=logf,
                                stderr=subprocess.STDOUT, **popen_kw)
        samp = sample_tree(proc.pid, os.path.join(stage_dir, "profile"))
        rc = proc.wait()
        if rc == 0 and spec.get("followup"):
            rc = subprocess.run(spec["followup"], stdout=logf,
                                stderr=subprocess.STDOUT).returncode
        wall = time.time() - t0
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        samp.terminate()
        try:
            samp.wait(timeout=10)
        except subprocess.TimeoutExpired:
            samp.kill()
        logf.close()

        # Check that a successful subprocess produced the declared outputs.
        missing_after = [o for o in spec["outputs"]
                         if not (os.path.exists(o) and os.path.getsize(o) > 0)]
        note = no_cnv_note(outcome_path) if rc == 0 else None
        if rc != 0:
            status = f"FAILED(rc={rc})"
            note = ""
        elif note:
            status = "NO_CNV"
            log(f"{stage}: NO_CNV ({note})")
            write_marker(self.outdir, stage, checkpoint_config, [outcome_path], inference)
        elif missing_after:
            status = "INCOMPLETE"
            note = f"process exited successfully but outputs are missing: {', '.join(os.path.basename(m) for m in missing_after)}"
            log(f"{stage}: INCOMPLETE — {note}")
        else:
            status = "ok"
            note = ""
            if inference and "numbat_version" not in inference:
                session = Path(self.outdir, "profile", "sessionInfo.txt").read_text()
                match = re.search(r"\bnumbat_([\w.\-]+)", session)
                if match:
                    inference["numbat_version"] = match[1]
            write_marker(self.outdir, stage, checkpoint_config, spec["outputs"], inference)
        pss_max, pss_p90 = summarize_pss(os.path.join(stage_dir, "profile"))
        row = {
            "stage": stage,
            "status": status,
            "wall_s": round(wall, 2),
            "user_s": round(r1.ru_utime - r0.ru_utime, 2),
            "sys_s": round(r1.ru_stime - r0.ru_stime, 2),
            "maxrss_mb": r1.ru_maxrss // 1024,
            "tree_pss_max_gib": round(pss_max, 2) if pss_max else "",
            "tree_pss_p90_gib": round(pss_p90, 2) if pss_p90 else "",
            "note": note,
        }
        self.rows.append(row)
        log(f"{stage}: {status} "
            f"wall={row['wall_s']}s user={row['user_s']}s "
            f"pss_max={row['tree_pss_max_gib']}GiB")
        return status in ("ok", "NO_CNV")

    def run(self):
        started = time.time()
        first = {"bam": "pileup", "infer": "infer"}.get(self.cfg.get("input_mode"), "starsolo")
        targets = STAGES[STAGES.index(first):]
        if self.only:
            targets = [stage for stage in targets if stage in self.only]
        for st in targets:
            ok = self.run_stage(st)
            if not ok:
                log(f"pipeline stopped at stage '{st}'")
                write_bench(self.rows, self.outdir)
                return 1
            if self.rows and self.rows[-1]["status"] == "NO_CNV":
                break
        path = write_bench(self.rows, self.outdir)
        log(f"done in {time.time() - started:.1f}s -> {path}")
        return 0


def load_config(path, overrides):
    from haploswift_config import normalize_genome

    if path == "-":
        cfg = json.load(sys.stdin)
    else:
        with open(path) as f:
            cfg = json.load(f)
    for k, v in overrides.items():
        if v is not None:
            cfg[k] = v
    for k in ("label", "outdir", "threads"):
        if k not in cfg:
            sys.exit(f"config missing required key: {k}")
    cfg["genome"] = normalize_genome(cfg.get("genome", "hg38"))
    return cfg


def main():
    ap = argparse.ArgumentParser(description="HaploSwift FASTQ->CNV pipeline")
    ap.add_argument("--config", required=True)
    ap.add_argument("--only", default=None, help="Comma-separated list of stages")
    ap.add_argument("--no-plots", action="store_true", help="Skip figure rendering")
    ap.add_argument("--force", action="store_true", help="Rerun completed stages")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--seed", default=None,
                    help="Link upstream intermediates from a previous run")
    a = ap.parse_args()

    cfg = load_config(a.config, {"outdir": a.outdir, "threads": a.threads})
    if a.no_plots:
        cfg["no_plots"] = True
    only = set(a.only.split(",")) if a.only else None
    return Pipeline(cfg, force=a.force, only=only, dry=a.dry_run,
                    seed=a.seed).run()


if __name__ == "__main__":
    sys.exit(main())
