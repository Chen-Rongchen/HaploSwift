# 正式 Benchmark 重放

正式测量使用优化引擎原始提交 `036d995d3f15606b04eaa3ceda416c9795c4a6a7` 及官方 Numbat 1.5.2。GitHub 重新归档的提交 `2dc78fa` 可用于取得相同源码，其 Git tree 为 `808f1a33f9366cddcbef577ce170df59424cf80d`。源码归档和逐文件 SHA-256 清单位于 [replay](../paper/benchmarks/replay)。

## 准备两个独立环境

从私有仓库取得 [冻结源码树](https://github.com/Chen-Rongchen/HaploSwift/tree/2dc78fa01711c77d7bea885f43ad5bb06ce90980)，解压到 `inputs/HaploSwift-036d995`。也可使用原冻结提交生成的同名源码包。下文命令均以当前交付仓库根目录为起点。

```bash
mkdir -p inputs/official inputs/official-packages
cp paper/benchmarks/replay/official-pixi.toml inputs/official/pixi.toml
cp inputs/HaploSwift-036d995/pixi.lock inputs/official/
(cd inputs/HaploSwift-036d995 && sha256sum --check ../../paper/benchmarks/replay/SOURCE_FILES_SHA256SUMS)
```

将 [hahmmr 1.0.0](https://cran.r-project.org/package=hahmmr)、[scistreer 1.2.0](https://cran.r-project.org/src/contrib/Archive/scistreer/) 和 [Numbat 1.5.2](https://cran.r-project.org/src/contrib/Archive/numbat/) 的源码包放入 `inputs/official-packages`。安装会核对归档字节，在独立 R 库编译三个未经修补的包，并记录运行时签名。

```bash
bash paper/benchmarks/replay/build_official.sh inputs/official inputs/official-packages
```

在冻结 HaploSwift 目录中运行 `pixi install`，再通过 `pixi run bash analysis/patches/fixed_v02/install.sh SCISTREER_TARBALL CCPHYLO_BINARY` 安装固定后端。两个参数分别是同一份 scistreer 源码和 Bioconda `ccphylo-0.9.2-h118bc1c_0` 中的 `bin/ccphylo`，脚本会验证两者及补丁的 SHA-256。当前交付版的 [后端安装脚本](../analysis/scripts/install_optimized.sh) 列出获取和解包方式。两个环境应在计时前安装完毕。

## 按冻结顺序重放

将九个冻结文件放入 `inputs/frozen_inputs`，保留 [inputs.tsv](../paper/benchmarks/records/inputs.tsv) 中的相对路径。当前外部归档入口仍待登记。

```bash
pixi run python paper/benchmarks/replay/benchmark.py run \
  --source inputs/HaploSwift-036d995 \
  --official inputs/official --inputs inputs/frozen_inputs \
  --output results/benchmark_replay --scaling
```

需要 Linux x86-64、systemd 用户会话、cgroup v2 和 numactl。原试验使用 NUMA 节点 0、CPU 16–31、每臂 180 GiB 的 cgroup 限额，禁用交换分区。不同机器可用 `--first-cpu` 和 `--numa` 指定同节点的 16 个连续逻辑 CPU。比较时记录新硬件和编译产物签名。每臂单独计时并约每两秒采样一次进程树 PSS，同时保存 cgroup 计费峰值和失败日志。验收检查退出码、OOM、输入细胞数、两轮树与推断表。成功后登记输出哈希，恢复时重新核验。失败后可先将失败臂目录移到独立路径，再恢复队列。

正式 22 臂顺序来自 [schedule.tsv](../paper/benchmarks/records/schedule.tsv)，保留初始 18 臂及 TNBC1 的四条追加记录。`--scaling` 按原服务器顺序在初始 18 臂和 TNBC1 追加四臂之间运行六条嵌套规模记录。按 10K 母集冻结条码顺序生成三个较小规模的子集并核对九个哈希。10K 端点沿用正式配对。

## 从已完成的归档重新汇总

```bash
pixi run python paper/benchmarks/replay/benchmark.py summarize \
  --archive inputs/official_numbat_152_v02_20261122 \
  --output results/benchmark_recomputed --scaling
```

该命令核验逐臂验收和已登记的输出清单，再重建初始三对、22 臂总表、最终中位数结果和完整性清单。规模汇总从两轮日志、树和工作量表提取阶段记录。早期规模归档使用 `endpoint.json` 登记两轮完成状态。

图源重建另需 Melanoma 机制归档、SNU601 DNA 比较和树可靠性表。完整实验归档根目录须包含 `official_numbat_152_v02_20261122` 与 `melanoma_nextgem` 两个子目录。

```bash
pixi run Rscript --vanilla paper/figures/prepare.R \
  inputs/server_runs inputs/event_tree_review/source results/figure_source
```

已签入的精简图源及绘图脚本可直接通过 `pixi run plot-paper` 重绘投稿图。
