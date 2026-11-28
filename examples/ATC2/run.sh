#!/usr/bin/env bash
# Run pixi run example-atc2 from the repository root.
set -euo pipefail
bash examples/ATC2/fetch.sh
bash analysis/scripts/install_optimized.sh
Rscript --vanilla examples/ATC2/prepare.R
python analysis/scripts/haploswift.py run --config examples/ATC2/infer.yaml
Rscript --vanilla examples/ATC2/verify.R
