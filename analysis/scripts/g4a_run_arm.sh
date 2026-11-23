#!/usr/bin/env bash
# Run one inference benchmark arm on the inputs from a completed FASTQ run.
# Usage: g4a_run_arm.sh <A|B|C> <pipeline_run_dir> <benchmark_dir>
set -euo pipefail

ARM="${1:?arm required: A|B|C}"
RUN="${2:?pipeline run directory required}"
BENCHMARK_DIR="${3:?benchmark output directory required}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

case "$ARM" in
  A) HMM=e1; PLN=reference ;;
  B) HMM=c1; PLN=reference ;;
  C) HMM=c1; PLN=agh40 ;;
  *) echo "unknown arm: $ARM (expected A|B|C)" >&2; exit 2 ;;
esac

RUNNAME="g4a_$ARM"
EXPECT_FILTER_SHA="51229cd3bf0be518da12aa286cd3bce08f0ea7f17b5dbb26defc5a793c2f415c"
RUN="$(realpath "$RUN")"
COUNT_RDS="$RUN/inputs/count_mat.rds"
ALLELE_RDS="$RUN/inputs/df_allele.rds"
CELLS="$RUN/starsolo/Solo.out/Gene/filtered/barcodes.tsv"
BASE="$(realpath -m "$BENCHMARK_DIR")/$RUNNAME"
OUTDIR="$BASE/numbat"
PROFDIR="$BASE/profile"
LOGDIR="$BASE/logs"
PSS="$BASE/pss.tsv"

# ---------- pre-run assertions ------------------------------------------------
fail() { echo "PREFLIGHT FAIL [$RUNNAME]: $*" >&2; exit 3; }

[ -f "$COUNT_RDS" ]  || fail "missing count_mat.rds"
[ -f "$ALLELE_RDS" ] || fail "missing df_allele.rds"
[ -f "$CELLS" ]      || fail "missing barcodes.tsv"

ACTUAL_FILTER_SHA=$(sha256sum "$ROOT/analysis/patches/final_clone_filter/attach.R" | cut -d' ' -f1)
[ "$ACTUAL_FILTER_SHA" = "$EXPECT_FILTER_SHA" ] \
  || fail "final_clone_filter sha $ACTUAL_FILTER_SHA != expected $EXPECT_FILTER_SHA"

for d in "$OUTDIR" "$PROFDIR" "$LOGDIR"; do
  [ -e "$d" ] && fail "output dir already exists (arms must use fresh dirs): $d"
done
mkdir -p "$OUTDIR" "$PROFDIR" "$LOGDIR"

# The PLN backend must be explicit; run_scale_pln.R defaults to agh40 when unset.
export HAPLOSWIFT_PLN_BACKEND="$PLN"
export HAPLOSWIFT_ROOT="$ROOT"
[ "$HAPLOSWIFT_PLN_BACKEND" = "$PLN" ] || fail "PLN backend not exported as expected"

{
  echo "arm=$ARM"
  echo "run_name=$RUNNAME"
  echo "hmm=$HMM"
  echo "pln=$PLN"
  echo "git_head=$(git -C "$ROOT" rev-parse HEAD)"
  echo "final_clone_filter_sha=$ACTUAL_FILTER_SHA"
  echo "count_rds_sha256=$(sha256sum "$COUNT_RDS" | cut -d' ' -f1)"
  echo "allele_rds_sha256=$(sha256sum "$ALLELE_RDS" | cut -d' ' -f1)"
  echo "cells_sha256=$(sha256sum "$CELLS" | cut -d' ' -f1)"
  echo "pixi_lock_sha256=$(sha256sum "$ROOT/pixi.lock" | cut -d' ' -f1)"
  echo "ncores=16 seed=1"
  echo "node_mem_available_kb=$(awk '/MemAvailable/{print $2}' /proc/meminfo)"
  echo "started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$BASE/arm_provenance.txt"

echo "ARM $ARM ($RUNNAME)  hmm=$HMM  pln=$PLN  out=$BASE"

# ---------- run with whole-process-tree PSS sampling -------------------------
cd "$ROOT"
START=$(date +%s)

/usr/bin/time -v -o "$BASE/time_v.txt" \
  pixi run --locked Rscript analysis/scripts/run_scale_pln.R \
    --cells "$CELLS" \
    --count_rds "$COUNT_RDS" \
    --allele_rds "$ALLELE_RDS" \
    --outdir "$OUTDIR" \
    --profdir "$PROFDIR" \
    --ncores 16 \
    --seed 1 \
    --plot FALSE \
    --backend "$HMM" \
  > "$LOGDIR/run.log" 2> "$LOGDIR/run.err" &
RUNPID=$!

pixi run --locked python analysis/scripts/hs_pss_sampler.py \
  --root-pid "$RUNPID" --interval 5 \
  --out "$PSS" --stop-pid "$RUNPID" \
  > "$LOGDIR/sampler.err" 2>&1 &
SAMPLERPID=$!

set +e
wait "$RUNPID"
RUNRC=$?
set -e

sleep 6
kill "$SAMPLERPID" 2>/dev/null || true
wait "$SAMPLERPID" 2>/dev/null || true

END=$(date +%s)
{
  echo "exit_code=$RUNRC"
  echo "wall_s=$((END - START))"
  echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "node_mem_available_after_kb=$(awk '/MemAvailable/{print $2}' /proc/meminfo)"
} >> "$BASE/arm_provenance.txt"

echo "wall_s=$((END - START)) exit=$RUNRC"
exit "$RUNRC"
