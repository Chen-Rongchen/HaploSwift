#!/usr/bin/env bash
# 在图件目录内核对本轮生成的规模图和图源，再重建审查包。
set -euo pipefail
sha256sum --check --strict scaling-render.sha256
scale=$(awk '$2 == "Fig3.pdf" || $2 == "Fig3_provisional.pdf" {print $2}' scaling-render.sha256)
case "$scale" in
  Fig3.pdf|Fig3_provisional.pdf) ;;
  *) printf '%s\n' "请先运行 draw.R 生成规模图及校验记录。" >&2; exit 1 ;;
esac
files=(README.md draw.R prepare.R package.sh scaling-render.sha256 Fig1.pdf Fig2.pdf "$scale" Fig4.pdf FigS{1,2,3,4}.pdf source/*.tsv source/*.tsv.gz)
sha256sum "${files[@]}" > SHA256SUMS
archive=../HaploSwift_v02_manuscript_figures.zip
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
zip -q "$stage/figures.zip" "${files[@]}" SHA256SUMS
unzip -tq "$stage/figures.zip"
mv "$stage/figures.zip" "$archive"
