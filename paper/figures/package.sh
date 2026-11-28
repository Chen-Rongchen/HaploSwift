#!/usr/bin/env bash
# Package the paired scaling figures and their source-table hashes from the same manifest.
set -euo pipefail
sha256sum --check --strict scaling-render.sha256
mapfile -t scaling_pdfs < <(awk '$2 ~ /^Fig[23](_provisional)?\.pdf$/ {print $2}' scaling-render.sha256)
case "${scaling_pdfs[*]}" in
  'Fig2.pdf Fig3.pdf'|'Fig2_provisional.pdf Fig3_provisional.pdf') ;;
  *) printf '%s\n' "Run draw.R first to generate the matching scaling figures and checksums." >&2; exit 1 ;;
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
