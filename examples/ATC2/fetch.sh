#!/usr/bin/env bash
# 从作者或官方发行渠道取回输入，原文件不随示例重新分发。
set -euo pipefail
d=data/ATC2_example
mkdir -p "$d"
cd "$d"
fetch() {
  local file=$1 sha=$2 url=$3
  if [[ ! -f "$file" ]] || ! echo "$sha  $file" | sha256sum --status -c -; then
    curl -fL --retry 3 --connect-timeout 12 -o "$file.part" "$url"
    echo "$sha  $file.part" | sha256sum -c -
    mv "$file.part" "$file"
  fi
}
src=https://raw.githubusercontent.com/kharchenkolab/numbat/stable/data
fetch count_mat_ATC2.rda 8baf2531e843561bdbdd51286525f2fe2f4b67d59463a39ed8dd22a84d7e2a76 "$src/count_mat_ATC2.rda"
fetch df_allele_ATC2.rda aa368d5400d78aba002d4bdbb028ee4489ee6e6585f908a7b39955ea0151d39e "$src/df_allele_ATC2.rda"
fetch Eagle_v2.4.1.tar.gz e83a3cfc127a226f7067873353070030e003fcdce5043f7f687038d64d63473b https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz
tar -xf Eagle_v2.4.1.tar.gz Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz
fetch ccphylo.conda 2aa83f0ae04681d1bb578f452d94ec808db4de99d4b5e6d29335bb25abbb1ca7 https://conda.anaconda.org/bioconda/linux-64/ccphylo-0.9.2-h118bc1c_0.conda
fetch scistreer_1.2.0.tar.gz 6c445f61042866d1aef2e8ccae402d79dab657f880a1b07d02db9819cf25cd0e https://cran.r-project.org/src/contrib/Archive/scistreer/scistreer_1.2.0.tar.gz
