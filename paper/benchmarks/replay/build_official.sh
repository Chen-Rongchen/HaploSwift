#!/usr/bin/env bash
# 编译原版源码，并在独立的 R 库登记运行时签名。
set -euo pipefail
replay=$(cd "$(dirname "$0")" && pwd)
project=$(realpath "$1")
archives=$(realpath "$2")
cd "$project"
sha256sum --check "$replay/OFFICIAL_ENVIRONMENT_SHA256SUMS"
(cd "$archives" && sha256sum --check "$replay/OFFICIAL_SOURCES_SHA256SUMS")
pixi install
# Pixi 默认跳过 Bioconda 的数据安装脚本。真实推断加载这些参考表。
pixi run bash -c '
  if ! Rscript --vanilla -e "quit(status = as.integer(!requireNamespace(\"GenomeInfoDbData\", quietly = TRUE)))"; then
    PREFIX="$CONDA_PREFIX" bash "$CONDA_PREFIX/bin/.bioconductor-genomeinfodbdata-post-link.sh"
  fi
'
mkdir -p official-lib preflight
for pkg in hahmmr_1.0.0 scistreer_1.2.0 numbat_1.5.2; do
  pixi run env R_LIBS_USER="$PWD/official-lib" R_LIBS="$PWD/official-lib" MAKEFLAGS=-j1 \
    R CMD INSTALL --library=official-lib "$archives/$pkg.tar.gz"
done
pixi run env R_LIBS_USER="$PWD/official-lib" R_LIBS="$PWD/official-lib" \
  Rscript --vanilla "$replay/check_official.R" . "$archives"
