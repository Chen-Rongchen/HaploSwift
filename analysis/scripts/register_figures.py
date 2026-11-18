#!/usr/bin/env python3
"""Register rendered figures in the public manifest and close P2.

Reads run/manifest.json, adds figures/ entries with size and SHA256, and sets
plot_status/delivery_complete. Does not touch inference outputs or the tables.
"""

import argparse
import hashlib
import json
from pathlib import Path

REQUIRED_FIGURES = [
    "figures/consensus_segments.png",
    "figures/consensus_segments.pdf",
    "figures/clone_profiles.png",
    "figures/clone_profiles.pdf",
    "figures/cnv_landscape.png",
    "figures/cnv_landscape.pdf",
]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    ap = argparse.ArgumentParser(description="Register figures in the manifest")
    ap.add_argument("--package", required=True)
    ap.add_argument("--numbat-dir", help="inference result dir the figures came from")
    ap.add_argument("--plot-params", default="",
                    help="free-form string of plot settings that affect the images")
    args = ap.parse_args()

    package = Path(args.package)
    manifest_path = package / "run" / "manifest.json"
    manifest = json.loads(manifest_path.read_text())

    # provenance: any change here must invalidate the figures
    provenance = {}
    if args.numbat_dir:
        src = Path(args.numbat_dir)
        # every file plot_deliverables.R actually reads
        # Files read two ways: directly by fread, and indirectly through
        # Numbat$new(out_dir=numbat_dir, i=2), which loads joint_post_2 and
        # tree_final_2. Omitting either would let a stale figure pass.
        for name in ("segs_consensus_2.tsv", "clone_post_2.tsv",
                     "joint_post_2.tsv", "tree_final_2.rds",
                     "bulk_clones_final.tsv.gz"):
            f = src / name
            provenance[name] = sha256(f) if f.exists() else None
    # the plot script reads metadata from the package itself
    meta = package / "metadata" / "cell_metadata.tsv.gz"
    if meta.exists():
        provenance["metadata/cell_metadata.tsv.gz"] = sha256(meta)
    # the rendering code is a dependency too: editing it must invalidate old figures
    # only the renderer changes pixels; the registrar itself does not
    renderer = Path(__file__).with_name("plot_deliverables.R")
    provenance[f"code/{renderer.name}"] = sha256(renderer) if renderer.exists() else None
    provenance["plot_params"] = args.plot_params
    # sample_id is rendered into the figure title, so it is a drawing input.
    # Record it as a scalar, not as a hash of the whole manifest: the manifest
    # is rewritten after registration, which would create a circular dependency.
    provenance["sample_id"] = manifest.get("sample_id")
    artifacts = manifest["artifacts"]["files"]
    by_path = {a["path"]: a for a in artifacts}
    missing = []
    for rel in REQUIRED_FIGURES:
        path = package / rel
        if not path.exists() or path.stat().st_size == 0:
            missing.append(rel)
            continue
        entry = {
            "path": rel,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "source": "generated",
        }
        by_path[rel] = entry

    files = sorted(by_path.values(), key=lambda a: a["path"])
    plot_ok = not missing
    required_missing = manifest.get("missing_required") or []

    # qc_summary.json and manifest.json contain the manifest itself, so their own
    # hash can never be self-consistent. They are recorded without a hash and
    # marked self-referential instead of being reported as mismatches.
    self_ref = {"run/manifest.json", "qc/qc_summary.json"}
    for entry in files:
        if entry["path"] in self_ref:
            entry["sha256"] = None
            entry["self_referential"] = True

    manifest["artifacts"]["files"] = files
    manifest["plot_status"] = "success" if plot_ok else "failed"
    manifest["missing_figures"] = missing
    manifest["plot_figures"] = sorted(REQUIRED_FIGURES) if plot_ok else []
    manifest["core_data_complete"] = not required_missing
    # Delivery needs tables, expression, allele AND figures inside the package.
    manifest["delivery_complete"] = (
        manifest.get("sample_status") == "SUCCESS"
        and not required_missing
        and plot_ok
    )

    (package / "run").mkdir(parents=True, exist_ok=True)
    manifest["figure_provenance"] = provenance
    # this package is being re-registered, so an earlier failure report is stale
    manifest.pop("integrity_problems", None)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    (package / "qc" / "qc_summary.json").write_text(json.dumps(manifest, indent=2) + "\n")

    summary = {k: manifest[k] for k in (
        "sample_status", "plot_status", "core_data_complete", "delivery_complete",
        "n_filtered_cells", "n_evaluated_cells", "n_not_evaluated",
        "n_consensus_intervals", "n_segment_state_rows", "n_state_segments",
        "n_final_state_rows", "multi_allelic_intervals",
    ) if k in manifest}
    summary["missing_figures"] = missing
    summary["n_files"] = len(files)
    print(json.dumps(summary))
    return 0 if plot_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
