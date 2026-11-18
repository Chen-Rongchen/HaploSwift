#!/usr/bin/env python3
"""Verify that a delivered package is still internally consistent.

Implements the invariant
    delivery_complete => required files valid
                       & registered hashes match
                       & figure provenance current

Nothing here recomputes science. It only re-reads what the manifest claims
and compares it with the bytes on disk, so a stale package cannot report
`complete` after an input or a plot script changed.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

REQUIRED_FIGURES = [
    "figures/consensus_segments.png",
    "figures/consensus_segments.pdf",
    "figures/clone_profiles.png",
    "figures/clone_profiles.pdf",
    "figures/cnv_landscape.png",
    "figures/cnv_landscape.pdf",
]

REQUIRED_DATA = [
    "metadata/cell_metadata.tsv.gz",
    "cnv/segments.tsv.gz",
    "cnv/cell_segment_states.tsv.gz",
    "cnv/cell_segment_final.tsv.gz",
    "cnv/clone_assignments.tsv.gz",
]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_manifest(package):
    path = package / "run" / "manifest.json"
    if not path.exists():
        return None, f"manifest missing: {path}"
    try:
        return json.loads(path.read_text()), None
    except json.JSONDecodeError as exc:
        return None, f"manifest is not valid JSON: {exc}"


def check_required(package, manifest):
    """R: every required file exists, is non-empty, and is registered."""
    problems = []
    registered = {a["path"] for a in manifest.get("artifacts", {}).get("files", [])}
    for rel in REQUIRED_DATA + REQUIRED_FIGURES:
        path = package / rel
        if not path.exists():
            problems.append(f"missing: {rel}")
        elif path.stat().st_size == 0:
            problems.append(f"empty: {rel}")
        elif rel not in registered:
            problems.append(f"not registered in manifest: {rel}")
    return problems


def check_hashes(package, manifest):
    """H: registered hashes still match the bytes on disk."""
    problems = []
    for entry in manifest.get("artifacts", {}).get("files", []):
        if entry.get("self_referential"):
            continue
        path = package / entry["path"]
        if not path.exists():
            problems.append(f"registered but absent: {entry['path']}")
            continue
        actual = sha256(path)
        if actual != entry.get("sha256"):
            problems.append(
                f"hash mismatch: {entry['path']} "
                f"(registered {entry['sha256'][:12]}, actual {actual[:12]})"
            )
    return problems


def check_provenance(package, manifest, numbat_dir, plot_params):
    """P: current plotting dependencies match what was registered."""
    recorded = manifest.get("figure_provenance")
    if not recorded:
        return ["no figure_provenance recorded"]

    problems = []
    sources = {}
    if numbat_dir:
        src = Path(numbat_dir)
        for name in ("segs_consensus_2.tsv", "clone_post_2.tsv",
                     "joint_post_2.tsv", "tree_final_2.rds",
                     "bulk_clones_final.tsv.gz"):
            f = src / name
            sources[name] = sha256(f) if f.exists() else None
    meta = package / "metadata" / "cell_metadata.tsv.gz"
    sources["metadata/cell_metadata.tsv.gz"] = sha256(meta) if meta.exists() else None
    renderer = Path(__file__).with_name("plot_deliverables.R")
    sources[f"code/{renderer.name}"] = sha256(renderer) if renderer.exists() else None
    if plot_params is not None:
        sources["plot_params"] = plot_params
    # sample_id is drawn in the title; a changed label must invalidate the figure
    sources["sample_id"] = manifest.get("sample_id")

    for key, current in sources.items():
        was = recorded.get(key)
        if was != current:
            problems.append(
                f"provenance changed: {key} "
                f"(registered {str(was)[:12]}, current {str(current)[:12]})"
            )
    return problems


def main():
    ap = argparse.ArgumentParser(description="Verify a HaploSwift delivery package")
    ap.add_argument("--package", required=True)
    ap.add_argument("--numbat-dir", help="inference dir the figures were built from")
    ap.add_argument("--plot-params", help="current plot settings string")
    ap.add_argument("--fix-status", action="store_true",
                    help="downgrade delivery_complete in the manifest when checks fail")
    args = ap.parse_args()

    package = Path(args.package)
    manifest, err = load_manifest(package)
    if err:
        print(f"FAIL {err}")
        return 1

    required = check_required(package, manifest)
    hashes = check_hashes(package, manifest)
    provenance = check_provenance(package, manifest, args.numbat_dir, args.plot_params)

    ok = not required and not hashes and not provenance
    print(f"package   {package}")
    print(f"required  {'ok' if not required else 'FAIL'}")
    for p in required:
        print(f"          - {p}")
    print(f"hashes    {'ok' if not hashes else 'FAIL'}")
    for p in hashes:
        print(f"          - {p}")
    print(f"provenance {'ok' if not provenance else 'FAIL'}")
    for p in provenance:
        print(f"          - {p}")
    print(f"verdict   {'COMPLETE' if ok else 'NOT COMPLETE'}")

    if not ok and args.fix_status:
        manifest["delivery_complete"] = False
        manifest["integrity_problems"] = required + hashes + provenance
        tmp = (package / "run" / ".manifest.json.tmp")
        tmp.write_text(json.dumps(manifest, indent=2) + "\n")
        tmp.replace(package / "run" / "manifest.json")
        print("          downgraded delivery_complete in manifest")

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
