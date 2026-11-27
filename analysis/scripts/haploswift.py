#!/usr/bin/env python3
"""Public wrapper. Inference itself stays in haploswift_pipeline.py."""

import argparse
import json
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PIPELINE = ROOT / "analysis" / "scripts" / "haploswift_pipeline.py"


def _pipeline(args, only):
    path = Path(args.config)
    command = [sys.executable, str(PIPELINE), "--config", str(path)]
    config_json = None
    if path.suffix.lower() in {".yaml", ".yml"}:
        from haploswift_config import compile_config, parse_simple_yaml

        config_json = json.dumps(compile_config(parse_simple_yaml(path.read_text())))
        command[-1] = "-"
    if only:
        command.extend(["--only", only])
    if args.outdir:
        command.extend(["--outdir", args.outdir])
    if args.force:
        command.append("--force")
    if args.dry_run:
        command.append("--dry-run")
    if getattr(args, "no_plots", False):
        command.append("--no-plots")
    return subprocess.run(command, input=config_json, text=True).returncode


def main():
    parser = argparse.ArgumentParser(description="HaploSwift public commands")
    with (ROOT / "pixi.toml").open("rb") as manifest:
        version = tomllib.load(manifest)["workspace"]["version"]
    parser.add_argument("--version", action="version", version=f"HaploSwift {version}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="Run from FASTQs, an indexed BAM, or prepared inputs")
    run.add_argument("--no-plots", action="store_true", help="Deliver exported data without figures")
    infer = sub.add_parser("infer", help="Infer CNVs from counts and phased alleles")
    for item in (run, infer):
        item.add_argument("--config", required=True)
        item.add_argument("--outdir")
        item.add_argument("--force", action="store_true")
        item.add_argument("--dry-run", action="store_true")

    from haploswift_export import add_export_arguments

    export = sub.add_parser("export", help="Write public tables from a completed result")
    add_export_arguments(export)

    args = parser.parse_args()
    if args.command == "run":
        return _pipeline(args, None)
    if args.command == "infer":
        return _pipeline(args, "infer")
    from haploswift_export import export_public

    return export_public(args)


if __name__ == "__main__":
    raise SystemExit(main())
