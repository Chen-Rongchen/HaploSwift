#!/usr/bin/env python3
"""Register rendered figures in the public manifest and close P2.

Reads run/manifest.json, adds figures/ entries with size and SHA256, and sets
plot_status/delivery_complete. Does not touch inference outputs or the tables.
"""

import argparse
import json
from pathlib import Path

from verify_package import (
    MANIFEST_FILES, REQUIRED_FIGURES, check_hashes, check_required,
    figure_provenance, load_manifest, sha256, write_manifest,
)


def main():
    ap = argparse.ArgumentParser(description="Register figures in the manifest")
    ap.add_argument("--package", required=True)
    ap.add_argument("--numbat-dir", help="inference result dir the figures came from")
    ap.add_argument("--plot-params", default="",
                    help="free-form string of plot settings that affect the images")
    args = ap.parse_args()

    package = Path(args.package)
    manifest, error = load_manifest(package)
    if error:
        print(error)
        return 1

    files = [a for a in manifest["artifacts"]["files"]
             if a["path"] not in MANIFEST_FILES and not a["path"].startswith("figures/")]
    manifest["artifacts"]["files"] = files
    data_problems = check_required(package, manifest, figures=False) + check_hashes(package, manifest)
    missing = []
    for rel in REQUIRED_FIGURES:
        path = package / rel
        if not path.is_file() or path.stat().st_size == 0:
            missing.append(rel)
            continue
        entry = {
            "path": rel,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "source": "generated",
        }
        files.append(entry)

    plot_ok = not missing
    manifest["artifacts"]["files"] = sorted(files, key=lambda a: a["path"])
    manifest["delivery_mode"] = "full"
    manifest["plot_status"] = "success" if plot_ok else "failed"
    manifest["missing_figures"] = missing
    manifest["plot_figures"] = sorted(REQUIRED_FIGURES) if plot_ok else []
    manifest["core_data_complete"] = not data_problems
    manifest["delivery_complete"] = not data_problems and plot_ok
    manifest["figure_provenance"] = figure_provenance(
        package, manifest, args.numbat_dir, args.plot_params
    )
    manifest.pop("integrity_problems", None)
    if data_problems:
        manifest["integrity_problems"] = data_problems
    write_manifest(package, manifest)

    summary = {k: manifest[k] for k in (
        "sample_status", "plot_status", "core_data_complete", "delivery_complete",
        "n_filtered_cells", "n_evaluated_cells", "n_not_evaluated",
        "n_consensus_intervals", "n_segment_state_rows", "n_state_segments",
        "n_final_state_rows", "multi_allelic_intervals",
    ) if k in manifest}
    summary["missing_figures"] = missing
    summary["n_files"] = len(files)
    print(json.dumps(summary))
    return 0 if manifest["delivery_complete"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
