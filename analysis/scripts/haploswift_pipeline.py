#!/usr/bin/env python3
"""Run the checkpointed FASTQ-to-CNV pipeline and record stage timings."""
import argparse
import gzip
from itertools import islice
import json
import os
import re
import resource
import shlex
import shutil
import subprocess
import sys
import tempfile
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


def no_cnv_note(result):
    return f"{result['reason']}: {result['message']}"


def md5_of(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sample_tree(pid, outdir):
    """Sample the current stage's process tree with PID identity tracking."""
    os.makedirs(outdir, exist_ok=True)
    path = Path(outdir, "tree_pss.tsv")
    path.unlink(missing_ok=True)
    script = os.path.join(ROOT, "analysis/scripts/hs_pss_sampler.py")
    return subprocess.Popen(
        [sys.executable, script, "--root-pid", str(pid), "--out", str(path),
         "--interval", "0.6", "--stop-pid", str(pid)],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )


def summarize_pss(outdir):
    """Calculate the maximum and 90th percentile process-tree PSS."""
    f = os.path.join(outdir, "tree_pss.tsv")
    if not os.path.exists(f):
        return None, None
    with open(f) as fh:
        import csv
        values = sorted(int(row["tree_pss_kb"]) / 1048576
                        for row in csv.DictReader(fh, delimiter="\t") if row["tree_pss_kb"])
    if not values:
        return None, None
    return values[-1], values[int(0.9 * (len(values) - 1))]


def write_bench(rows, outdir):
    path = os.path.join(outdir, "benchmark.tsv")
    cols = ["stage", "status", "wall_s", "user_s", "sys_s",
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

    @property
    def inference_status_path(self):
        return Path(self.outdir, "profile", "inference_status.json")

    def inference_outcome(self, *, legacy=False):
        path = self.inference_status_path
        if not path.is_file():
            return None
        try:
            result = json.loads(path.read_text())
        except json.JSONDecodeError:
            return None
        if not isinstance(result, dict):
            return None
        if result.get("status") == "NO_CNV":
            return result
        if result.get("status") != "SUCCESS":
            return None

        # Signed v0.2.8 successes explicitly required round 2 outputs. Recover legacy state
        # from those checkpoints. Current runs use their recorded status and completed round.
        if legacy and "completed_round" not in result:
            from haploswift_checkpoint import marker_path

            marker = marker_path(self.outdir, "infer")
            signed = json.loads(marker.read_text()) if marker.is_file() else {}
            outputs = signed.get("outputs", [])
            required = Path(self.outdir, "numbat", "clone_post_2.tsv")
            if outputs == [str(required)]:
                result["completed_round"] = 2
        if type(result.get("completed_round")) is int and result["completed_round"] in (1, 2):
            return result
        return None

    def inference_outputs(self, outcome):
        if outcome is None:
            return []
        outputs = [self.inference_status_path]
        if outcome["status"] == "SUCCESS":
            nb = Path(self.outdir, "numbat")
            final = outcome["completed_round"]
            outputs.extend(nb / f"{name}_{final}.tsv" for name in (
                "segs_consensus", "clone_post", "joint_post", "exp_post", "allele_post", "geno"))
            outputs.extend(nb / f"{name}_{final}.rds" for name in ("treeML", "mut_graph", "tree_final"))
            outputs.extend(nb / name for name in ("bulk_clones_final.tsv.gz", "hc.rds"))
            if self.cfg.get("engine") != "standalone":
                outputs.append(nb / "numbat_result.rds")
        return outputs

    def archive_inference(self):
        previous = [Path(self.outdir, entry) for entry in ("numbat", "profile", "logs/infer", "package")]
        previous = [path for path in previous if path.is_dir() and any(path.iterdir())]
        if previous:
            backup = Path(tempfile.mkdtemp(prefix="previous-inference-", dir=self.outdir))
            for path in previous:
                path.rename(backup / path.name)
            log(f"infer: previous files saved in {backup}")

    def rscript_command(self, standalone):
        override = self.cfg.get("rscript")
        if override:
            return [override] if os.path.isfile(override) else shlex.split(override)
        manifest = "pixi.toml" if standalone else "analysis/legacy/pixi.toml"
        return ["pixi", "run", "--locked", "--manifest-path", os.path.join(ROOT, manifest), "Rscript"]

    def spec(self, stage):
        c, od, lb = self.cfg, self.outdir, self.label
        standalone = c.get("engine") == "standalone"
        rscript_cmd = self.rscript_command(standalone)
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
        core_inputs = {}
        if standalone and stage in ("vcfprep", "allele", "infer"):
            description = Path(ROOT, "analysis/core/DESCRIPTION").read_text()
            core_inputs["core_version"] = next(line.split()[1] for line in description.splitlines()
                                               if line.startswith("Version:"))
        preparation_package = ["haploswiftCore"] if standalone else []
        patched = os.path.join(ROOT, "analysis/patches/p4_eagle/pileup_and_phase_eagle.R")

        if stage == "starsolo":
            star = resolve_star(c)
            if not star:
                return None, ("STAR binary not found: set star_binary, $STAR, or "
                              "pixi.toml [activation.env].STAR")
            out = c["starsolo_outdir"]
            scratch = c.get("star_tmpdir") or os.path.join(out, "_STARtmp")
            reads = [c[key] for key in c.get("solo_read_order", ("fastq_r2", "fastq_r1"))]
            paired_flags = []
            if c.get("solo_barcode_mate", 0):
                paired_flags = ["--soloBarcodeMate", str(c["solo_barcode_mate"]), "--clip5pNbases",
                                str(c["solo_r1_clip"]), "0"]
            return {
                "cmd": [star, "--runThreadN", str(c["threads"]),
                        "--runMode", "alignReads",
                        "--genomeDir", c["star_index"],
                        "--readFilesIn", *reads, *paired_flags,
                        "--readFilesCommand", "zcat",
                        "--soloType", "CB_UMI_Simple",
                        "--soloCBwhitelist", c["barcode_whitelist"],
                        "--soloCBstart", "1", "--soloCBlen", str(c.get("solo_cb_len", 16)),
                        "--soloUMIstart", str(c.get("solo_umi_start", 17)), "--soloUMIlen", str(c.get("solo_umi_len", 12)),
                        "--soloBarcodeReadLength", "0",
                        "--soloFeatures", "Gene",
                        "--soloStrand", c.get("solo_strand", "Forward"),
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
                "cmd": [c.get("samtools", "samtools"),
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
                    return None, f"BAM mode cannot find input files: {', '.join(missing)}"
                stem = os.path.splitext(c["bam"])[0]
                index = next((p for p in (c["bam"] + ".bai", stem + ".bai", c["bam"] + ".csi", stem + ".csi")
                              if os.path.isfile(p)), None)
                if index is None:
                    return None, "BAM mode requires a BAI or CSI index beside the BAM"
                inputs["bam_inputs"] = [file_state(path) for path in (c["bam"], index, c["barcodes"])]
            elif not c.get("barcodes") or not os.path.isfile(c["barcodes"]) or os.path.getsize(c["barcodes"]) == 0:
                return None, "STARsolo produced no filtered cell barcodes for allele counting. Check the chemistry, whitelist and STARsolo Gene summary."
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
                "cmd": rscript_cmd + [os.path.join(ROOT, "analysis/scripts/hs_vcfprep.R"),
                                       patched, od, self.label, *preparation_package],
                "checkpoint_inputs": core_inputs,
                "outputs": [os.path.join(od, "phasing", f"{self.label}_chr{c_}.vcf.gz")
                            for c_ in (1, 22)],
            }, None

        if stage == "phase":
            return {
                "cmd": rscript_cmd + [os.path.join(ROOT, "analysis/scripts/p4_eagle_phasing.R"),
                                       patched, od, self.label, c["paneldir"], c["gmap"],
                                       c["eagle"], str(c["threads"]),
                                       str(c.get("eagle_concurrency", 6)),
                                       str(c.get("eagle_threads", 2))],
                "outputs": [os.path.join(od, "phasing", f"{self.label}_chr{c_}.phased.vcf.gz")
                            for c_ in (1, 11, 22)],
            }, None

        if stage == "allele":
            return {
                "cmd": rscript_cmd + [os.path.join(ROOT, "analysis/scripts/p4_eagle_allele.R"),
                                       patched, od, self.label, c.get("genome", "hg38"), c["gmap"],
                                       *preparation_package],
                "checkpoint_inputs": core_inputs,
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
                "cmd": rscript_cmd + [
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
            if standalone:
                paths = (count_rds, allele_rds, cells_file)
                for path in paths:
                    if not os.path.isfile(path):
                        return None, f"Missing standalone inference input: {path}"
                script = os.path.join(ROOT, "analysis/scripts/run_core.R")
                return {
                    "cmd": rscript_cmd + ["--vanilla", script, count_rds, allele_rds, cells_file,
                                          od, str(c["threads"]), str(c.get("seed", 1)), core_inputs["core_version"],
                                          json.dumps(c.get("stage_workers", {}))],
                    "env": {**os.environ, "HAPLOSWIFT_ROOT": ROOT},
                    "checkpoint_inputs": {**core_inputs,
                                          "benchmark": os.environ.get("HAPLOSWIFT_BENCHMARK") == "1",
                                          "prepared_inputs": [file_state(path) for path in paths]},
                    "outputs": [self.inference_status_path],
                }, None
            fixed = c.get("engine") == "fixed_v02"
            entry = "analysis/patches/fixed_v02/entry.R" if fixed else "analysis/scripts/run_scale_pln.R"
            return {
                "cmd": rscript_cmd + [os.path.join(ROOT, entry),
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
                "checkpoint_inputs": {"benchmark": os.environ.get("HAPLOSWIFT_BENCHMARK") == "1",
                                      "group_hmm_validation": 1},
                "outputs": [self.inference_status_path],
            }, None

        if stage == "export":
            from haploswift_checkpoint import marker_path
            from verify_package import REQUIRED_DATA

            outcome = self.inference_outcome(legacy=True)
            if not outcome or outcome["status"] != "SUCCESS":
                return None, "export requires a successful recorded inference round"
            final = outcome["completed_round"]
            count_rds, allele_rds = self.inference_inputs()
            pkg = c.get("export_dir") or os.path.join(od, "package")
            delivery_mode = "data" if c.get("no_plots") else "full"
            exp_dir = c.get("expression_dir", "")
            if not exp_dir and c.get("input_mode") not in {"bam", "infer"}:
                exp_dir = os.path.join(c["starsolo_outdir"], "Solo.out", "Gene", "filtered")
            nb = os.path.join(od, "numbat")
            cmd = [sys.executable, os.path.join(ROOT, "analysis/scripts/haploswift_export.py"),
                   "--sample-id", c.get("label", "sample"),
                   "--barcodes", c.get("cells") or os.path.join(exp_dir, "barcodes.tsv"),
                   "--clone-post", os.path.join(nb, f"clone_post_{final}.tsv"),
                   "--segments", os.path.join(nb, f"segs_consensus_{final}.tsv"),
                   "--joint-post", os.path.join(nb, f"joint_post_{final}.tsv"),
                   "--clone-tree", os.path.join(nb, f"tree_final_{final}.rds"),
                   "--count-rds", count_rds,
                   "--allele-rds", allele_rds,
                   "--rscript-command", shlex.join(rscript_cmd),
                   "--delivery-mode", delivery_mode]
            outputs = [*REQUIRED_DATA, "run/manifest.json", "qc/qc_summary.json", "cnv/cell_phylogeny.rds"]
            if exp_dir:
                cmd.extend(["--expression-dir", exp_dir])
                outputs.extend(f"expression/{name}.gz" for name in ("matrix.mtx", "features.tsv", "barcodes.tsv"))
            if allele_rds:
                cmd.extend(["--allele-rds-copy", allele_rds])
                outputs.append("allele/phased_allele_counts.rds")
            marker = marker_path(od, "infer")
            if marker.is_file():
                cmd.extend(["--inference-checkpoint", str(marker)])
            if self.inference_outcome():
                cmd.extend(["--inference-status", str(self.inference_status_path)])
            cmd.extend(["--outdir", pkg])
            return {"cmd": cmd,
                    "checkpoint_inputs": {"count_rds": count_rds, "allele_rds": allele_rds,
                                          "delivery_mode": delivery_mode, "export_schema": 1,
                                          "completed_round": final},
                    "outputs": [os.path.join(pkg, rel) for rel in outputs]}, None

        if stage == "figures":
            if c.get("no_plots"):
                return None, "no_plots=true"
            from verify_package import REQUIRED_FIGURES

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
                if any(source["role"] == "inference_status"
                       for source in m.get("artifacts", {}).get("inputs", [])):
                    outcome = self.inference_outcome()
                    if (not outcome or outcome["status"] != "SUCCESS"
                            or outcome["completed_round"] != m.get("inference", {}).get("completed_round")):
                        return None, "figures require the successful inference round recorded by export"
                # Earlier ATC2 packages use plots from the legacy R package.
                rscript_cmd = self.rscript_command(m.get("inference", {}).get("implementation") == "standalone")
                figures_pending = (m.get("plot_status") != "success"
                                   or not m.get("figure_provenance"))
            # plot_deliverables.R takes three POSITIONAL args, then register the
            # figures so plot_status/delivery_complete and hashes stay in sync.
            plot_cmd = rscript_cmd + [os.path.join(ROOT, "analysis/scripts/plot_deliverables.R"),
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
                    "outputs": [os.path.join(pkg, rel) for rel in REQUIRED_FIGURES]}, None

        raise ValueError(f"unknown stage {stage}")

    def run_stage(self, stage):
        spec, reason = self.spec(stage)
        if spec is None:
            skipped = self.dry or (stage == "figures" and self.cfg.get("no_plots"))
            status = "SKIPPED" if skipped else "BLOCKED"
            log(f"{stage}: {status} ({reason})")
            self.rows.append({"stage": stage, "status": status, "note": reason})
            return skipped

        from haploswift_checkpoint import invalidate, reusable, write_marker
        checkpoint_config = self.cfg | spec.get("checkpoint_inputs", {})
        prior = self.inference_outcome(legacy=True) if stage == "infer" and not self.force else None
        outputs = self.inference_outputs(prior) if stage == "infer" else spec["outputs"]
        if outputs and not self.force and not spec.get("force") and reusable(
            self.outdir, stage, checkpoint_config, outputs
        ):
            if prior and prior["status"] == "NO_CNV":
                note = no_cnv_note(prior)
                log(f"{stage}: NO_CNV (checkpoint; {note})")
                self.rows.append({"stage": stage, "status": "NO_CNV", "note": note})
                return True
            log(f"{stage}: SKIP (outputs and signature match)")
            self.rows.append({"stage": stage, "status": "skipped",
                              "note": f"{len(outputs)} outputs signed"})
            return True
        if self.dry:
            log(f"{stage}: would run -> {' '.join(spec['cmd'][:6])} ...")
            return True
        if stage == "infer":
            self.archive_inference()
        invalidate(self.outdir, stage)

        # STAR creates its scratch directory. Remove stale STAR scratch on retries.
        if stage == "starsolo":
            # STAR can exit 0 with only R2 alignments when every R1 ends inside the 5-prime adapter.
            clip = self.cfg.get("solo_r1_clip", 0)
            if clip:
                for lane in self.cfg["fastq_r1"].split(","):
                    with gzip.open(lane, "rb") as reads:
                        if any(len(seq.rstrip()) > clip for seq in islice(reads, 1, None, 4)):
                            continue
                    reason = (f"No R1 transcript sequence after the {clip}-base prefix in {lane}. "
                              "Use the R2-only chemistry for short R1 libraries.")
                    log(f"starsolo: BLOCKED ({reason})")
                    self.rows.append({"stage": stage, "status": "BLOCKED", "note": reason})
                    return False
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
                "engine": "optimized" if implementation == "fixed_v02" else implementation,
                "implementation": implementation,
                "haploswift_version": version,
            }
            if implementation == "fixed_v02":
                inference["numbat_version"] = "1.5.2"
            logf.write(f"HaploSwift inference {json.dumps(inference)}\n")
            logf.flush()

        r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        t0 = time.monotonic()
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
        wall = time.monotonic() - t0
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        samp.terminate()
        try:
            samp.wait(timeout=10)
        except subprocess.TimeoutExpired:
            samp.kill()
        logf.close()

        # Check that a successful subprocess produced the declared outputs.
        outcome = self.inference_outcome() if stage == "infer" and rc == 0 else None
        outputs = self.inference_outputs(outcome) if stage == "infer" else spec["outputs"]
        missing_after = [o for o in outputs if not (os.path.isfile(o) and os.path.getsize(o) > 0)]
        note = ""
        if rc != 0:
            status = f"FAILED(rc={rc})"
            if stage == "infer":
                self.inference_status_path.unlink(missing_ok=True)
        elif stage == "infer" and outcome is None:
            status = "INCOMPLETE"
            note = "process exited successfully without a valid inference status"
        elif outcome and outcome["status"] == "NO_CNV":
            status = "NO_CNV"
            note = no_cnv_note(outcome)
            log(f"{stage}: NO_CNV ({note})")
            write_marker(self.outdir, stage, checkpoint_config, outputs, inference | outcome)
        elif missing_after:
            status = "INCOMPLETE"
            note = f"process exited successfully but outputs are missing: {', '.join(os.path.basename(m) for m in missing_after)}"
            log(f"{stage}: INCOMPLETE — {note}")
            if stage == "infer":
                self.inference_status_path.unlink(missing_ok=True)
        else:
            status = "ok"
            if inference and inference["implementation"] == "standard":
                session = Path(self.outdir, "profile", "sessionInfo.txt").read_text()
                match = re.search(r"\bnumbat_([\w.\-]+)", session)
                if match:
                    inference["numbat_version"] = match[1]
            write_marker(self.outdir, stage, checkpoint_config, outputs,
                         inference | outcome if outcome else None)
        pss_max, pss_p90 = summarize_pss(os.path.join(stage_dir, "profile"))
        row = {
            "stage": stage,
            "status": status,
            "wall_s": round(wall, 2),
            "user_s": round(r1.ru_utime - r0.ru_utime, 2),
            "sys_s": round(r1.ru_stime - r0.ru_stime, 2),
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
