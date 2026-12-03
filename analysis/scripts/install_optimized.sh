#!/usr/bin/env bash
# Fetch and build the optimized backend in the installed Pixi environment.
set -euo pipefail
d=data/haploswift_backend
mkdir -p "$d"
exec 9>"$d/fetch.lock"
flock 9
fetch() {
  local file=$1 sha=$2 url=$3
  if [[ ! -f "$d/$file" ]] || ! echo "$sha  $d/$file" | sha256sum --status -c -; then
    curl -fL --retry 3 --retry-all-errors --connect-timeout 12 -o "$d/$file.part" "$url"
    echo "$sha  $d/$file.part" | sha256sum -c -
    mv "$d/$file.part" "$d/$file"
  fi
}
fetch ccphylo.conda 2aa83f0ae04681d1bb578f452d94ec808db4de99d4b5e6d29335bb25abbb1ca7 https://conda.anaconda.org/bioconda/linux-64/ccphylo-0.9.2-h118bc1c_0.conda
fetch scistreer_1.2.0.tar.gz 6c445f61042866d1aef2e8ccae402d79dab657f880a1b07d02db9819cf25cd0e https://cran.r-project.org/src/contrib/Archive/scistreer/scistreer_1.2.0.tar.gz
unzip -p "$d/ccphylo.conda" 'pkg-*.tar.zst' | zstd -dc | tar -xO bin/ccphylo > "$d/ccphylo"
if ! Rscript --vanilla -e 'quit(status=as.integer(!requireNamespace("GenomeInfoDbData", quietly=TRUE)))'; then
  annotation=GenomeInfoDbData_1.2.13.tar.gz
  fetch "$annotation" 51a33c432e65261ef81a7c2039b17cbdf7a0b417376fdb7ada4d618566f7074e "https://bioconductor.org/packages/3.20/data/annotation/src/contrib/$annotation"
  R CMD INSTALL "$d/$annotation"
fi
if [[ ${1:-} == --standalone-core ]]; then
  fetch ccphylo-0.9.2.tar.gz 3b54f27706ff345e196152420d2e4cc8efde16b9965ee2cd149c375e08b7ab6b https://bitbucket.org/genomicepidemiology/ccphylo/get/0.9.2.tar.gz
fi
bash analysis/patches/fixed_v02/install.sh "$d/scistreer_1.2.0.tar.gz" "$d/ccphylo" "$@"
