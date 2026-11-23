#!/usr/bin/env bash
# 通过锁定 Pixi 环境运行；固定入口的安装器负责核验补丁、程序和函数签名。
set -euo pipefail
d=data/ATC2_example
unzip -p "$d/ccphylo.conda" 'pkg-*.tar.zst' | zstd -dc | tar -xO bin/ccphylo > "$d/ccphylo"
if ! Rscript --vanilla -e 'quit(status=as.integer(!requireNamespace("GenomeInfoDbData", quietly=TRUE)))'; then
  annotation=GenomeInfoDbData_1.2.13.tar.gz
  curl -fL --retry 3 -o "$d/$annotation" "https://bioconductor.org/packages/3.20/data/annotation/src/contrib/$annotation"
  echo "8798e58b89d84d9fa6a85f2191704668  $d/$annotation" | md5sum -c -
  R CMD INSTALL "$d/$annotation"
fi
bash analysis/patches/fixed_v02/install.sh "$d/scistreer_1.2.0.tar.gz" "$d/ccphylo"
python analysis/scripts/haploswift.py infer --help
