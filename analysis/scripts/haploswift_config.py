#!/usr/bin/env python3
"""Compile the frozen public YAML config into the existing pipeline JSON."""

import json
import os
import sys
from pathlib import Path
from typing import NamedTuple


def _parse_scalar(text):
    text = text.strip().strip('"').strip("'")
    if text.lower() == "true":
        return True
    if text.lower() == "false":
        return False
    try:
        return int(text)
    except ValueError:
        return text


def parse_simple_yaml(text):
    """Parse the indentation-based mappings used by the frozen config."""
    root = {}
    stack = [(-1, root)]
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip(" "))
        key, sep, value = raw.strip().partition(":")
        if not sep:
            raise ValueError(f"unsupported YAML line: {raw}")
        while stack and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        if value.strip():
            parent[key] = _parse_scalar(value)
        else:
            child = {}
            parent[key] = child
            stack.append((indent, child))
    return root


def normalize_genome(genome):
    if genome not in ("hg38", "GRCh38"):
        raise ValueError(f"Only the GRCh38/hg38 reference genome is supported (received {genome!r})")
    return "hg38"


class FastqLayout(NamedTuple):
    umi_length: int
    whitelist: str
    strand: str = "Forward"
    r1_clip: int = 0
    cb_length: int = 16


FASTQ_LAYOUTS = {
    "10x_3pv2": FastqLayout(10, "737K-august-2016.txt"),
    "10x_3pv3": FastqLayout(12, "3M-february-2018.txt"),
    "10x_3pv3.1": FastqLayout(12, "3M-february-2018.txt"),
    "10x_3pv4": FastqLayout(12, "3M-3pgex-may-2023_TRU.txt"),
    "10x_5pv2_r2": FastqLayout(10, "737K-august-2016.txt", "Reverse"),
    "10x_5pv2_pe": FastqLayout(10, "737K-august-2016.txt", r1_clip=39),
    "10x_5pv3_r2": FastqLayout(12, "3M-5pgex-jan-2023.txt", "Reverse"),
    "10x_5pv3_pe": FastqLayout(12, "3M-5pgex-jan-2023.txt", r1_clip=41),
}


def compile_config(public):
    inputs = public["input"]
    mode = inputs.get("mode", "fastq")
    if mode not in {"fastq", "bam", "infer"}:
        raise ValueError(f"unsupported input mode: {mode}")
    chemistry = inputs.get("chemistry")
    if mode == "fastq" and chemistry not in FASTQ_LAYOUTS:
        raise ValueError(f"FASTQ input requires one of: {', '.join(FASTQ_LAYOUTS)}")
    engine = public.get("engine", "standalone")
    if engine == "optimized":
        engine = "fixed_v02"
    if engine not in ("standard", "fixed_v02", "standalone"):
        raise ValueError("Unknown inference engine")
    pln_fit = public.get("pln_fit", "reuse" if engine in ("fixed_v02", "standalone") else "reference")
    if engine in ("fixed_v02", "standalone") and (pln_fit != "reuse" or public.get("hmm_backend", "c1") != "c1"):
        raise ValueError("The optimized engine requires the C1 backend and PLN integral reuse")
    if pln_fit not in ("reference", "reuse"):
        raise ValueError("pln_fit must be reference or reuse")
    reference = public.get("reference", {})
    resources = public.get("resources", {})
    stage_workers = resources.get("stage_workers", {})
    if stage_workers and engine != "standalone":
        raise ValueError("resources.stage_workers requires the standalone core")
    output = public.get("output", {})
    scratch_dir = resources.get("scratch_dir")
    compiled = {
        "label": public["sample_id"],
        # the same identity under the name the manifest and figures use
        "sample_id": public["sample_id"],
        "threads": public.get("threads", resources.get("threads", 16)),
        "stage_workers": stage_workers,
        "pln_fit": pln_fit,
        "engine": engine,
        "input_mode": mode,
        "seed": public.get("seed", 1),
        "outdir": output["directory"],
        "genome": normalize_genome(reference.get("genome", "hg38")),
        "cellsnp_mode": "T",
        "hmm_backend": public.get("hmm_backend", "c1"),
        "eagle_concurrency": resources.get("eagle_jobs", 6),
        "eagle_threads": resources.get("eagle_threads_per_job", 2),
        "star_tmpdir": os.path.join(scratch_dir, "starsolo") if scratch_dir else "",
        "solo_cb_len": 16,
        "solo_umi_start": 17,
        "solo_umi_len": 10,
        "star_index": reference.get("star_index", ""),
        "snp_vcf": reference.get("snp_vcf", ""),
        "paneldir": reference.get("eagle_panel", ""),
        "gmap": reference.get("eagle_map", ""),
        "gtf": reference.get("gtf", ""),
        "fastq_r1": inputs.get("r1", ""),
        "fastq_r2": inputs.get("r2", ""),
        "barcode_whitelist": public.get("barcodes", {}).get("whitelist", ""),
        "cellsnp": public.get("binaries", {}).get("cellsnp", "cellsnp-lite"),
        "eagle": public.get("binaries", {}).get("eagle", "eagle"),
        "samtools": public.get("binaries", {}).get("samtools", "samtools"),
        "bcftools": public.get("binaries", {}).get("bcftools", "bcftools"),
        "schema_version": "haploswift.config/1",
        "public_config": True,
    }
    if "bamsort_ram" in resources:
        limit = resources["bamsort_ram"]
        if mode != "fastq" or type(limit) is not int or limit <= 0:
            raise ValueError("resources.bamsort_ram requires FASTQ input and a positive integer in bytes")
        compiled["bamsort_ram"] = limit
    if "rscript" in public.get("binaries", {}):
        compiled["rscript"] = public["binaries"]["rscript"]
    if mode == "fastq":
        layout = FASTQ_LAYOUTS[chemistry]
        paired = layout.r1_clip > 0
        compiled.update(
            fastq_chemistry=chemistry,
            alignment_mode="paired-end" if paired else "R2-only",
            solo_read_order=["fastq_r1", "fastq_r2"] if paired else ["fastq_r2", "fastq_r1"],
            solo_barcode_mate=1 if paired else 0,
            solo_cb_len=layout.cb_length, solo_umi_start=layout.cb_length + 1,
            solo_umi_len=layout.umi_length, solo_strand=layout.strand, solo_r1_clip=layout.r1_clip,
        )
        barcode_dir = public.get("barcodes", {}).get("directory")
        if barcode_dir and not compiled["barcode_whitelist"]:
            compiled["barcode_whitelist"] = os.path.join(barcode_dir, layout.whitelist)
    if mode == "infer":
        compiled.update(count_rds=inputs["count_rds"], allele_rds=inputs["allele_rds"],
                        cells=inputs["cells"])
    if mode == "bam":
        required = [key for key in ("bam", "count_rds", "cells") if not inputs.get(key)]
        required += [f"reference.{key}" for key in ("snp_vcf", "eagle_panel", "eagle_map")
                     if not reference.get(key)]
        if required:
            raise ValueError(f"BAM mode is missing required settings: {', '.join(required)}")
        compiled.update(bam=inputs["bam"], expression_rds=inputs["count_rds"],
                        cells=inputs["cells"], barcodes=inputs["cells"])
    known = {"sample_id", "input", "reference", "resources", "output",
             "barcodes", "binaries", "threads", "seed", "hmm_backend", "pln_fit", "engine"}
    unknown = sorted(set(public) - known)
    if unknown:
        raise ValueError(f"unknown top-level config keys: {', '.join(unknown)}")
    return compiled


def main():
    source = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    compiled = compile_config(parse_simple_yaml(source.read_text()))
    destination.write_text(json.dumps(compiled, indent=2) + "\n")
    print(destination)


if __name__ == "__main__":
    main()
