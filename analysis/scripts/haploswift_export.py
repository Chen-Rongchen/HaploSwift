#!/usr/bin/env python3
"""Export frozen public tables from a completed Numbat directory.

This does not run inference. h5ad is intentionally omitted until anndata is
in the pixi environment.
"""

import argparse
import csv
import gzip
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


def _rows(path):
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        yield from reader


def _write_tsv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with gzip.open(tmp, "wt") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join("" if v is None else str(v) for v in row) + "\n")
    tmp.replace(path)


def _rscript(code):
    subprocess.run(["Rscript", "-e", code], check=True)


def _count_summary(count_rds, dest):
    code = f"""
suppressPackageStartupMessages(library(Matrix))
cm <- readRDS({json.dumps(str(count_rds))})
if (is.null(colnames(cm))) stop("count matrix has no cell names")
umi <- colSums(cm)
genes <- colSums(cm > 0)
out <- data.frame(cell=names(umi), n_umi=as.integer(umi), n_genes=as.integer(genes))
write.table(out, {json.dumps(str(dest))}, sep="\t", quote=FALSE, row.names=FALSE)
"""
    _rscript(code)


def _allele_summary(allele_rds, dest):
    code = f"""
ad <- readRDS({json.dumps(str(allele_rds))})
if (!("cell" %in% names(ad))) stop("allele table has no cell column")
tab <- as.data.frame(table(ad$cell), stringsAsFactors=FALSE)
names(tab) <- c("cell", "n_snp")
write.table(tab, {json.dumps(str(dest))}, sep="\t", quote=FALSE, row.names=FALSE)
"""
    _rscript(code)


def _segment_id(row):
    chrom = row.get("CHROM") or row.get("chrom")
    start = row.get("seg_start")
    end = row.get("seg_end")
    label = row.get("seg_cons") or row.get("cnv_state") or ""
    return f"{chrom}:{start}-{end}:{label}"


def _sha256(path):
    import hashlib
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _artifact_manifest(out, inputs):
    """Every published file with its size and hash, plus where it came from."""
    out = Path(out)
    produced = []
    for path in sorted(out.rglob("*")):
        if path.is_file():
            produced.append({
                "path": str(path.relative_to(out)),
                "bytes": path.stat().st_size,
                "sha256": _sha256(path),
                "source": "generated",
            })
    sources = []
    for name, value in inputs.items():
        if not value:
            continue
        p = Path(value)
        sources.append({
            "role": name,
            "path": str(p),
            "exists": p.exists(),
            "bytes": p.stat().st_size if p.exists() else None,
            "sha256": _sha256(p) if p.exists() else None,
        })
    return {"files": produced, "inputs": sources}


def export_public(args):
    out = Path(args.outdir)
    barcodes = [line.strip() for line in Path(args.barcodes).read_text().splitlines() if line.strip()]
    clones = {row["cell"]: row for row in _rows(args.clone_post)}
    segments = list(_rows(args.segments))
    # A chromosome interval can carry several joint states at once: after
    # multi-allelic expansion the consensus table names 20d while joint_post
    # splits it into 20c_amp and 20c_bamp. Keying by coordinates alone would
    # merge them, so such intervals are expanded into one row per state and
    # the segment id keeps the state suffix. Every id in
    # cell_segment_states.tsv therefore appears in segments.tsv.
    joint_states = {}
    if args.joint_post:
        for row in _rows(args.joint_post):
            ikey = (row.get("CHROM", ""), row.get("seg_start", ""), row.get("seg_end", ""))
            joint_states.setdefault(ikey, set()).add(row.get("cnv_state", ""))
    segment_rows = []
    index = 0
    multi_allelic_count = 0
    for row in segments:
        ikey = (row.get("CHROM", ""), row.get("seg_start", ""), row.get("seg_end", ""))
        sid = _segment_id(row)
        states = sorted(joint_states.get(ikey, []))
        if len(states) > 1:
            multi_allelic_count += 1
            for state in states:
                index += 1
                segment_rows.append((
                    f"{sid}|{state}", row.get("CHROM", ""), row.get("seg_start", ""),
                    row.get("seg_end", ""), state, row.get("seg_cons", ""),
                    index, "split_by_state",
                ))
        else:
            index += 1
            segment_rows.append((
                sid, row.get("CHROM", ""), row.get("seg_start", ""),
                row.get("seg_end", ""), row.get("cnv_state", ""), row.get("seg_cons", ""),
                index, "single_state",
            ))
    _write_tsv(
        out / "cnv" / "segments.tsv.gz",
        ["segment_id", "chrom", "start", "end", "cnv_state", "seg_cons",
         "column_index", "state_mapping"],
        segment_rows,
    )

    burden = {}
    state_rows = []
    # map (chrom, start, end, state) -> segment_id exactly as written above
    id_lookup = {}
    for sid, chrom, start, end, state, _cons, _idx, mapping in segment_rows:
        id_lookup[(chrom, start, end, state)] = sid
        if mapping == "single_state":
            id_lookup.setdefault((chrom, start, end, None), sid)
    # After multi-allelic expansion a physical interval carries several
    # mutually exclusive state rows per cell (chr20: amp 0.797 vs bamp 0.203).
    # The row with the larger p_cnv is that cell's final call for the interval;
    # the others stay in the table as the alternative representation.
    per_interval_best = {}
    final_rows = []
    if args.joint_post:
        seen = set()
        totals = {}
        altered = {}
        # A physical interval can carry several joint states at once (chr20:
        # 20c_amp and 20c_bamp over the same 18.5 Mb). Counting each row would
        # double that stretch of DNA in cnv_burden, so altered length is the
        # union of interval coordinates per cell, not a sum over rows.
        altered_intervals = {}
        for row in _rows(args.joint_post):
            key = (row["cell"], row.get("CHROM", ""), row.get("seg", ""))
            if key in seen:
                continue
            seen.add(key)
            length = int(row["seg_end"]) - int(row["seg_start"]) + 1
            totals[row["cell"]] = totals.get(row["cell"], 0) + length
            state = row.get("cnv_state", "")
            if state in {"amp", "bamp", "del", "bdel"}:
                altered_intervals.setdefault(row["cell"], []).append(
                    (row.get("CHROM", ""), int(row["seg_start"]), int(row["seg_end"]))
                )
            ikey = (row.get("CHROM", ""), row.get("seg_start", ""), row.get("seg_end", ""))
            ident = id_lookup.get((*ikey, state)) or id_lookup.get((*ikey, None))
            if ident and row["cell"] in clones:
                try:
                    pcnv = float(row.get("p_cnv", "nan"))
                except (TypeError, ValueError):
                    pcnv = float("nan")
                state_rows.append((row["cell"], ident, state, pcnv))
                # collapse to the physical interval: amp and bamp are
                # alternatives for the same DNA, so only the higher p_cnv wins
                pkey = (row["cell"], ident.split("|")[0])
                if pkey not in per_interval_best or (
                    pcnv == pcnv and pcnv > per_interval_best[pkey][0]
                ):
                    per_interval_best[pkey] = (pcnv, state)
        for cell, spans in altered_intervals.items():
            merged = []
            for chrom, start, end in sorted(spans):
                if merged and merged[-1][0] == chrom and start <= merged[-1][2] + 1:
                    merged[-1][2] = max(merged[-1][2], end)
                else:
                    merged.append([chrom, start, end])
            altered[cell] = sum(end - start + 1 for _, start, end in merged)
        burden = {
            cell: f"{altered.get(cell, 0) / total:.6f}"
            for cell, total in totals.items() if total
        }
        # one row per (cell, PHYSICAL interval): strip the |state suffix so the
        # amp/bamp alternatives collapse to the single higher-probability call
        for (cell, ident), (_pcnv, state) in per_interval_best.items():
            final_rows.append((cell, ident.split("|")[0], state))
    _write_tsv(
        out / "cnv" / "cell_segment_states.tsv.gz",
        ["cell_barcode", "segment_id", "cnv_state"],
        state_rows,
    )

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        counts = {}
        alleles = {}
        if args.count_rds:
            dest = tmp / "counts.tsv"
            _count_summary(args.count_rds, dest)
            counts = {row["cell"]: row for row in _rows(dest)}
        if args.allele_rds:
            dest = tmp / "alleles.tsv"
            _allele_summary(args.allele_rds, dest)
            alleles = {row["cell"]: row["n_snp"] for row in _rows(dest)}

    evaluated_cells = {
        barcode for barcode in barcodes
        if clones.get(barcode) is not None
        and (barcode in alleles if args.allele_rds else True)
    }
    _write_tsv(
        out / "cnv" / "cell_segment_states.tsv.gz",
        ["cell_barcode", "segment_id", "cnv_state", "p_cnv"],
        [row for row in state_rows if row[0] in evaluated_cells],
    )
    evaluated_final = [row for row in final_rows if row[0] in evaluated_cells]
    _write_tsv(
        out / "cnv" / "cell_segment_final.tsv.gz",
        ["cell_barcode", "segment_id", "cnv_state"],
        evaluated_final,
    )

    metadata = []
    assignments = []
    n_success = n_missing = 0
    for barcode in barcodes:
        clone = clones.get(barcode)
        has_allele = barcode in alleles if args.allele_rds else True
        evaluated = clone is not None and has_allele
        call = ""
        if evaluated:
            raw = clone.get("compartment_opt", "").lower()
            call = {"tumor": "Tumor", "normal": "Normal"}.get(raw, "")
            n_success += 1
            assignments.append((barcode, clone.get("clone_opt", ""), call, clone.get("p_cnv", "")))
        else:
            n_missing += 1
        count = counts.get(barcode, {})
        metadata.append((
            barcode, args.sample_id,
            count.get("n_umi", ""), count.get("n_genes", ""),
            alleles.get(barcode, "") if evaluated else "",
            call if evaluated else "",
            clone.get("p_cnv", "") if evaluated else "",
            clone.get("clone_opt", "") if evaluated else "",
            burden.get(barcode, "") if evaluated else "",
            "SUCCESS" if evaluated else "NOT_EVALUATED",
        ))
    header = [
        "cell_barcode", "sample_id", "n_umi", "n_genes", "n_snp_covered",
        "malignancy_call", "malignancy_prob", "clone_id", "cnv_burden",
        "inference_status",
    ]
    _write_tsv(out / "metadata" / "cell_metadata.tsv.gz", header, metadata)
    _write_tsv(
        out / "cnv" / "clone_assignments.tsv.gz",
        ["cell_barcode", "clone_id", "malignancy_call", "malignancy_prob"],
        assignments,
    )
    tree_src = Path(args.clone_tree) if args.clone_tree else None
    if tree_src and tree_src.exists():
        dest = out / "cnv" / "cell_phylogeny.rds"
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(tree_src, dest)

    if args.expression_dir:
        src = Path(args.expression_dir)
        dest_dir = out / "expression"
        dest_dir.mkdir(parents=True, exist_ok=True)
        # STARsolo writes uncompressed 10x files; normalise to .gz in the package
        for name in ("matrix.mtx", "features.tsv", "barcodes.tsv"):
            plain, gz = src / name, src / f"{name}.gz"
            target = dest_dir / f"{name}.gz"
            if gz.exists():
                shutil.copyfile(gz, target)
            elif plain.exists():
                with plain.open("rb") as fin, gzip.open(target, "wb") as fout:
                    shutil.copyfileobj(fin, fout)

    if args.allele_rds_copy:
        src = Path(args.allele_rds_copy)
        if src.exists():
            dest_dir = out / "allele"
            dest_dir.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dest_dir / "phased_allele_counts.rds")

    sample_status = args.sample_status
    artifacts = _artifact_manifest(out, inputs={
        "clone_post": args.clone_post,
        "segments": args.segments,
        "joint_post": args.joint_post,
        "count_rds": args.count_rds,
        "allele_rds": args.allele_rds,
        "clone_tree": args.clone_tree,
        "barcodes": args.barcodes,
    })
    required = {"metadata/cell_metadata.tsv.gz", "cnv/segments.tsv.gz",
                "cnv/cell_segment_states.tsv.gz", "cnv/cell_segment_final.tsv.gz",
                "cnv/clone_assignments.tsv.gz"}
    present = {a["path"] for a in artifacts["files"]}
    missing_required = sorted(required - present)
    if args.expression_dir:
        expr_required = {"expression/matrix.mtx.gz", "expression/features.tsv.gz",
                         "expression/barcodes.tsv.gz"}
        missing_required = sorted(set(missing_required) |
                                  (expr_required - present))
    if args.allele_rds_copy:
        missing_required = sorted(set(missing_required) |
                                  ({"allele/phased_allele_counts.rds"} - present))
    manifest = {
        "sample_id": args.sample_id,
        "sample_status": sample_status,
        "n_filtered_cells": len(barcodes),
        "n_evaluated_cells": n_success,
        "n_not_evaluated": n_missing,
        # 41 genomic segments from Numbat; 42 rows after multi-allelic expansion.
        # Keep both so downstream code never confuses the two denominators.
        "n_consensus_intervals": len(segments),
        "n_segment_state_rows": len(segment_rows),
        "n_state_segments": len({row[1] for row in state_rows}),
        "n_final_state_rows": len(evaluated_final),
        "multi_allelic_intervals": multi_allelic_count,
        "table_export_complete": not missing_required,
        "core_data_complete": not missing_required,
        "export_status": "SUCCESS" if not missing_required else "FAILED",
        "plot_status": "pending",
        # Delivery needs the figures too, so this stays false until they exist
        # in the package. Inference success is independent of plotting.
        "delivery_complete": False,
        "missing_required": missing_required,
        "h5ad": "not_written_optional",
        "artifacts": artifacts,
    }
    checkpoint = getattr(args, "inference_checkpoint", None)
    if checkpoint:
        inference = json.loads(Path(checkpoint).read_text()).get("inference")
        if inference:
            manifest["inference"] = inference
    (out / "run").mkdir(parents=True, exist_ok=True)
    (out / "qc").mkdir(parents=True, exist_ok=True)
    (out / "run" / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "qc" / "qc_summary.json").write_text(json.dumps(manifest, indent=2) + "\n")
    # regenerate the file list so it also covers the two manifests just written
    manifest["artifacts"] = _artifact_manifest(out, inputs={
        "clone_post": args.clone_post, "segments": args.segments,
        "joint_post": args.joint_post, "count_rds": args.count_rds,
        "allele_rds": args.allele_rds, "clone_tree": args.clone_tree,
        "barcodes": args.barcodes,
    })
    (out / "run" / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({k: v for k, v in manifest.items() if k != "artifacts"}))
    return 0


def add_export_arguments(parser):
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--barcodes", required=True)
    parser.add_argument("--clone-post", required=True)
    parser.add_argument("--segments", required=True)
    parser.add_argument("--joint-post")
    parser.add_argument("--count-rds")
    parser.add_argument("--allele-rds")
    parser.add_argument("--clone-tree")
    parser.add_argument("--expression-dir",
                        help="10x matrix directory to copy into the public package")
    parser.add_argument("--allele-rds-copy",
                        help="phased allele table to copy into the public package")
    parser.add_argument("--sample-status", default="SUCCESS")
    parser.add_argument("--inference-checkpoint", help="HaploSwift inference checkpoint from the same run")
    parser.add_argument("--outdir", required=True)


def main():
    parser = argparse.ArgumentParser(description="Export public HaploSwift tables")
    add_export_arguments(parser)
    return export_public(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
