#!/usr/bin/env bash
# Run pixi run example-atc2 from the repository root.
set -euo pipefail
bash examples/ATC2/fetch.sh
pixi run --locked install-core
Rscript --vanilla examples/ATC2/prepare.R
python analysis/scripts/haploswift.py run --config examples/ATC2/infer.yaml
Rscript --vanilla examples/ATC2/verify.R
