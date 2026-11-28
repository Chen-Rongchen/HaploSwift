#!/usr/bin/env bash
# Rebuild tables and figures from the completed RDS result. Resolve paths from the repository root.
set -euo pipefail
out=results/ATC2_example
n=$out/numbat
d=data/ATC2_example
p=$out/package
if [[ ! -f "$p/run/manifest.json" ]]; then
  provenance=()
  if [[ -f "$out/checkpoints/infer.json" ]]; then
    provenance=(--inference-checkpoint "$out/checkpoints/infer.json")
  fi
  python analysis/scripts/haploswift.py export --sample-id ATC2 --barcodes "$d/cells.tsv" \
    --clone-post "$n/clone_post_2.tsv" --segments "$n/segs_consensus_2.tsv" \
    --joint-post "$n/joint_post_2.tsv" --clone-tree "$n/tree_final_2.rds" \
    --count-rds "$d/counts.rds" --allele-rds "$d/alleles.rds" \
    "${provenance[@]}" --outdir "$p"
fi
python analysis/scripts/haploswift_config.py examples/ATC2/infer.yaml "$out/figure_config.json"
python analysis/scripts/haploswift_pipeline.py --config "$out/figure_config.json" --only figures --force
