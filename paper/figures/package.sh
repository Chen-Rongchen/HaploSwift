#!/usr/bin/env bash
# 规模图与源表的哈希共用一份清单，正式与暂定图始终成对入包。
set -euo pipefail
sha256sum --check --strict scaling-render.sha256
mapfile -t scaling_pdfs < <(awk '$2 ~ /^Fig[23](_provisional)?\.pdf$/ {print $2}' scaling-render.sha256)
case "${scaling_pdfs[*]}" in
  'Fig2.pdf Fig3.pdf'|'Fig2_provisional.pdf Fig3_provisional.pdf') ;;
  *) printf '%s\n' "请先运行 draw.R 生成同版规模图及校验记录。" >&2; exit 1 ;;
esac
files=(README.md draw.R architecture.R fig1a_redrawn.svg mechanisms.R prepare.R verify_render.py package.sh scaling-render.sha256 source/*.tsv source/*.tsv.gz)
for format in pdf svg png; do
  files+=("Fig1.$format" "${scaling_pdfs[0]%.pdf}.$format" "${scaling_pdfs[1]%.pdf}.$format" "Fig4.$format" FigS{1,2,3,4}."$format")
done
sha256sum "${files[@]}" > SHA256SUMS
archive=../HaploSwift_manuscript_figures.zip
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
zip -q "$stage/figures.zip" "${files[@]}" SHA256SUMS
unzip -tq "$stage/figures.zip"
mv "$stage/figures.zip" "$archive"
