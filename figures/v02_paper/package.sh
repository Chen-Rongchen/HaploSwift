#!/usr/bin/env bash
# 在图件目录内重建审查包和校验表。
set -euo pipefail
scale=Fig3_provisional.pdf
if [[ -f Fig3.pdf ]]; then
  scale=Fig3.pdf
fi
files=(README.md draw.R prepare.R package.sh Fig1.pdf Fig2.pdf "$scale" Fig4.pdf FigS{1,2,3,4}.pdf source/*.tsv source/*.tsv.gz)
sha256sum "${files[@]}" > SHA256SUMS
archive=../HaploSwift_v02_manuscript_figures.zip
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
zip -q "$stage/figures.zip" "${files[@]}" SHA256SUMS
unzip -tq "$stage/figures.zip"
mv "$stage/figures.zip" "$archive"
