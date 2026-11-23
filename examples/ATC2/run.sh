#!/usr/bin/env bash
# 在仓库根目录通过 pixi run example-atc2 执行。
set -euo pipefail
bash examples/ATC2/fetch.sh
bash analysis/scripts/install_optimized.sh
Rscript --vanilla examples/ATC2/prepare.R
python analysis/scripts/haploswift.py infer --config examples/ATC2/infer.yaml
bash examples/ATC2/figures.sh
Rscript --vanilla examples/ATC2/verify.R
