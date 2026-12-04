"""Stage signatures for resume. Plot-only settings do not invalidate compute."""

import hashlib
import json
from pathlib import Path

STAGE_KEYS = {
    "starsolo": ["fastq_r1", "fastq_r2", "star_index", "threads", "barcode_whitelist",
                 "solo_cb_len", "solo_umi_start", "solo_umi_len"],
    "bamindex": ["bam"],
    "pileup": ["bam", "barcodes", "snp_vcf", "threads", "cellsnp_mode"],
    "vcfprep": ["snp_vcf", "genome"],
    "phase": ["paneldir", "gmap", "eagle", "eagle_concurrency", "eagle_threads"],
    "allele": ["genome", "gmap"],
    "convert": ["gtf", "expression_rds"],
    "infer": ["count_rds", "allele_rds", "cells", "threads", "seed", "hmm_backend", "final_clone_filter_sha"],
    "export": ["label", "sample_id", "count_rds", "allele_rds", "cells", "starsolo_outdir",
               "expression_dir", "export_dir", "delivery_mode", "export_schema", "completed_round"],
    # figures depend only on display settings, so plot tweaks never invalidate inference
    # sample_id is drawn in the figure title, so a label change must re-render;
    # the export outputs are covered by their own stage signature. A transient
    # "rendered but unregistered" state forces a rerun but is NOT signed, so the
    # persisted signature stays stable across recoveries.
    "figures": ["label", "sample_id", "no_plots", "export_dir"],
}
DOWNSTREAM = {
    "starsolo": ["bamindex", "pileup", "vcfprep", "phase", "allele", "convert", "infer", "export", "figures"],
    "bamindex": ["pileup", "vcfprep", "phase", "allele", "convert", "infer", "export", "figures"],
    "pileup": ["vcfprep", "phase", "allele", "convert", "infer", "export", "figures"],
    "vcfprep": ["phase", "allele", "convert", "infer", "export", "figures"],
    "phase": ["allele", "convert", "infer", "export", "figures"],
    "allele": ["convert", "infer", "export", "figures"],
    "convert": ["infer", "export", "figures"],
    "infer": ["export", "figures"],
    "export": ["figures"],
    "figures": [],
}


def signature(stage, config):
    payload = {key: config.get(key) for key in STAGE_KEYS[stage]}
    # Existing 3-prime STARsolo checkpoints used forward-strand R2 alignment.
    if stage == "starsolo":
        defaults = {"solo_strand": "Forward", "solo_r1_clip": 0, "solo_barcode_mate": 0,
                    "solo_read_order": ["fastq_r2", "fastq_r1"]}
        payload.update((key, config[key]) for key, default in defaults.items()
                       if config.get(key, default) != default)
    if stage == "pileup" and "bam_inputs" in config:
        payload["bam_inputs"] = config["bam_inputs"]
    if stage == "convert" and "expression_input" in config:
        payload["expression_input"] = config["expression_input"]
    # The original v0.1.1 fit signature predates this key. Retain it for historical resumption.
    if stage == "infer" and config.get("pln_fit", "reference") != "reference":
        payload["pln_fit"] = config["pln_fit"]
    if stage == "infer" and config.get("engine") == "fixed_v02":
        payload["engine"] = "fixed_v02"
    if stage in ("vcfprep", "allele", "infer") and config.get("engine") == "standalone":
        payload.update(engine="standalone", core_version=config.get("core_version"))
        if stage == "infer":
            payload["prepared_inputs"] = config.get("prepared_inputs")
            if config.get("stage_workers"):
                payload["stage_workers"] = config["stage_workers"]
    if stage == "infer" and config.get("benchmark"):
        payload["benchmark"] = True
    if stage == "infer" and "group_hmm_validation" in config:
        payload["group_hmm_validation"] = config["group_hmm_validation"]
    raw = json.dumps(payload, sort_keys=True, default=str).encode()
    return hashlib.sha256(raw).hexdigest()


def marker_path(outdir, stage):
    return Path(outdir) / "checkpoints" / f"{stage}.json"


def write_marker(outdir, stage, config, outputs, inference=None):
    path = marker_path(outdir, stage)
    path.parent.mkdir(parents=True, exist_ok=True)
    marker = {
        "stage": stage,
        "signature": signature(stage, config),
        "outputs": [str(item) for item in outputs],
    }
    if inference:
        marker["inference"] = inference
    path.write_text(json.dumps(marker, indent=2) + "\n")


def reusable(outdir, stage, config, outputs):
    """A stage is reusable only when its marker and every declared output exist."""
    path = marker_path(outdir, stage)
    if not path.exists():
        return False
    saved = json.loads(path.read_text())
    if saved.get("signature") != signature(stage, config):
        return False
    return all(Path(item).is_file() and Path(item).stat().st_size > 0 for item in outputs)


def invalidate(outdir, stage):
    for name in [stage, *DOWNSTREAM[stage]]:
        path = marker_path(outdir, name)
        if path.exists():
            path.unlink()
