#!/usr/bin/env bash
# Install the validated patches and DNJ executable in the active Pixi environment.
set -euo pipefail
archive=$(realpath "$1")
binary=$(realpath "$2")
patchfile=$(realpath "$(dirname "$0")/../nni_branch_lengths/scistreer-1.2.0.patch")
prefix=$(Rscript --vanilla -e 'cat(dirname(dirname(R.home())))')
test "$prefix/bin/R" -ef "$(command -v R)"
mkdir -p "$prefix/libexec/haploswift"
exec 9>"$prefix/libexec/haploswift/install.lock"
flock 9
printf '%s  %s\n' 6c445f61042866d1aef2e8ccae402d79dab657f880a1b07d02db9819cf25cd0e "$archive" 94e1780def3df119b019712d4da2ecec08f696da6a9dc1d0dd077777ee3cbfe7 "$patchfile" eb269f5020efd601cac9b0972df421b0dc77708ce434c914250715da213f13cc "$binary" | sha256sum -c -
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
tar -xzf "$archive" -C "$tmp"
patch -d "$tmp/scistreer" -p1 < "$patchfile"
lib="$prefix/lib/R/haploswift-fixed"
mkdir -p "$lib" "$prefix/libexec/haploswift"
R CMD INSTALL --library="$lib" "$tmp/scistreer"
install -m 755 "$binary" "$prefix/libexec/haploswift/ccphylo"
root=$(cd "$(dirname "$0")/../../.." && pwd)
if ! Rscript --vanilla -e 'quit(status = as.integer(!requireNamespace("GenomeInfoDbData", quietly = TRUE)))'; then
  PREFIX="$prefix" bash "$prefix/bin/.bioconductor-genomeinfodbdata-post-link.sh"
fi
if [[ ${3:-} == --standalone-core ]]; then
  src="$tmp/ccphylo"
  mkdir "$src"
  tar -xzf "$(dirname "$binary")/ccphylo-0.9.2.tar.gz" -C "$src" --strip-components=1
  compiler=${CC:-x86_64-conda-linux-gnu-cc}
  CPATH="$prefix/include${CPATH:+:$CPATH}" make -C "$src" -j2 CC="$compiler" libccphylo.a
  "$compiler" -O3 -std=c99 -I"$src" -I"$prefix/include" -L"$prefix/lib" -Wl,--wrap=loadPhy -o "$tmp/ccphylo-packed" \
    "$src/main.c" "$root/analysis/core/packed_reader.c" "$src/libccphylo.a" -lm -lpthread -lz
  install -m 755 "$tmp/ccphylo-packed" "$prefix/libexec/haploswift/ccphylo-packed"
  install -Dm644 "$src/LICENSE.txt" "$prefix/share/licenses/ccphylo-packed/LICENSE.txt"
  export R_LIBS_USER="$lib"
  HS_PLN_CXX="$(pixi run --locked --manifest-path "$root/analysis/patches/pln_fit_reuse/toolchain/pixi.toml" sh -c 'command -v x86_64-conda-linux-gnu-c++')"
  export HS_PLN_CXX
  # Build a copy so concurrent installations never share compiler intermediates.
  mkdir "$tmp/haploswiftCore"
  cp -R "$root/analysis/core"/{DESCRIPTION,NAMESPACE,LICENSE,R,data,src,inst,man} "$tmp/haploswiftCore/"
  R CMD INSTALL --library="$lib" "$tmp/haploswiftCore"
  Rscript --vanilla "$root/analysis/core/check_packed_nj.R"
else
  Rscript --vanilla "$root/analysis/patches/fixed_v02/seal.R" "$root"
fi
