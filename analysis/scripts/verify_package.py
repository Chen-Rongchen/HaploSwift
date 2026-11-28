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

QC_SUMMARY = "qc/qc_summary.json"
RUN_MANIFEST = "run/manifest.json"
MANIFEST_FILES = (QC_SUMMARY, RUN_MANIFEST)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_manifest(package):
    path = package / RUN_MANIFEST
    if not path.exists():
        return None, f"manifest missing: {path}"
    try:
        manifest = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        return None, f"manifest is not valid JSON: {exc}"
    if not isinstance(manifest, dict):
        return None, "manifest is not a JSON object"
    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, dict) or not isinstance(artifacts.get("files"), list):
        return None, "manifest has no artifact list"
    if any(not isinstance(entry, dict) or not isinstance(entry.get("path"), str)
           for entry in artifacts["files"]):
        return None, "manifest contains an invalid artifact entry"
    return manifest, None


def write_manifest(package, manifest):
    # Write the QC copy before updating the run manifest. Both record the same content.
    content = json.dumps(manifest, indent=2) + "\n"
    for rel in MANIFEST_FILES:
        path = package / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_suffix(".json.tmp")
        temp.write_text(content)
        temp.replace(path)


def check_required(package, manifest, *, figures=None):
    """R: every required file exists, is non-empty, and is registered."""
    problems = []
    if manifest.get("sample_status") != "SUCCESS":
        problems.append("sample_status is not SUCCESS")
    mode = manifest.get("delivery_mode", "full")
    if mode not in {"data", "full"}:
        problems.append(f"unsupported delivery_mode: {mode}")
    if "delivery_mode" in manifest:
        qc_path = package / QC_SUMMARY
        if not qc_path.is_file():
            problems.append(f"missing: {QC_SUMMARY}")
        elif qc_path.read_bytes() != (package / RUN_MANIFEST).read_bytes():
            problems.append("QC summary differs from run manifest")
    if figures is None:
        figures = mode == "full"
    required = set(REQUIRED_DATA) | set(manifest.get("required_data", []))
    # The legacy manifest lists only the supplemental files missing from export.
    required.update(manifest.get("missing_required") or [])
    if figures:
        required.update(REQUIRED_FIGURES)
        if manifest.get("plot_status") != "success":
            problems.append("plot_status is not success")
    registered = {a["path"] for a in manifest.get("artifacts", {}).get("files", [])}
    for rel in sorted(required):
        path = package / rel
        if not path.is_file():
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
        if entry["path"] in MANIFEST_FILES and entry.get("self_referential"):
            continue
        path = package / entry["path"]
        if not path.is_file():
            problems.append(f"registered but absent: {entry['path']}")
            continue
        actual = sha256(path)
        registered = entry.get("sha256")
        if actual != registered:
            problems.append(
                f"hash mismatch: {entry['path']} "
                f"(registered {str(registered)[:12]}, actual {actual[:12]})"
            )
    return problems


def figure_provenance(package, manifest, numbat_dir, plot_params):
    sources = {}
    if numbat_dir:
        src = Path(numbat_dir)
        completed_round = manifest.get("inference", {}).get("completed_round", 2)
        names = [f"{stem}_{completed_round}.tsv" for stem in (
            "segs_consensus", "clone_post", "joint_post",
        )]
        names.extend([f"tree_final_{completed_round}.rds", "bulk_clones_final.tsv.gz"])
        # Numbat$new() loads these additional files from the same round. Legacy manifests list only the five above.
        if "delivery_mode" in manifest:
            names.extend(f"{stem}_{completed_round}.tsv" for stem in (
                "exp_post", "allele_post", "geno",
            ))
            names.extend(f"{stem}_{completed_round}.rds" for stem in ("treeML", "mut_graph"))
            names.append("hc.rds")
        for name in names:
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
    return sources


def check_provenance(package, manifest, numbat_dir, plot_params):
    """P: current plotting dependencies match what was registered."""
    if manifest.get("delivery_mode") == "data":
        return []
    recorded = manifest.get("figure_provenance")
    if not recorded:
        return ["no figure_provenance recorded"]

    problems = []
    for key, current in figure_provenance(package, manifest, numbat_dir, plot_params).items():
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
    provenance_status = "not requested" if manifest.get("delivery_mode") == "data" else (
        "FAIL" if provenance else "ok"
    )
    print(f"provenance {provenance_status}")
    for p in provenance:
        print(f"          - {p}")
    print(f"verdict   {'COMPLETE' if ok else 'NOT COMPLETE'}")

    if not ok and args.fix_status:
        manifest["delivery_complete"] = False
        manifest["integrity_problems"] = required + hashes + provenance
        write_manifest(package, manifest)
        print("          downgraded delivery_complete in manifest")

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
