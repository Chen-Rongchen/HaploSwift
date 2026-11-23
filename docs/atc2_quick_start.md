# ATC2 快速上手

ATC2 是一个 173 细胞的 CNV 阳性示例。从项目根目录执行以下命令。环境为 Linux x86-64，需要 [Pixi](https://pixi.sh/) 和系统工具 `bash`、`curl`、`tar`、`unzip`、`patch` 和 `sha256sum`。

```bash
pixi install
pixi run smoke
pixi run example-atc2
```

完整任务执行以下步骤。需要单独检查某一步时，可以运行对应命令。

```bash
bash examples/ATC2/fetch.sh
pixi run bash analysis/scripts/install_optimized.sh
pixi run Rscript --vanilla examples/ATC2/prepare.R
pixi run haploswift run --config examples/ATC2/infer.yaml
pixi run verify-atc2
```

`fetch.sh` 从发布方获取 Numbat 的 ATC2 表达矩阵和分相等位计数及 Eagle 2.4.1 的 hg38 遗传图谱，并核对 SHA-256。各资源随脚本从原发行渠道获取。安装脚本从上游获取 scistreer 1.2.0 和 CCPhylo 0.9.2，构建本地优化后端并登记数值内核。推断启动时核对实际加载的函数及二进制签名。

`prepare.R` 在 `data/ATC2_example/` 生成两个 RDS 及输入条码清单。遗传距离沿用 hg38 图谱左端点赋值，图谱覆盖外保留缺失。配置固定随机种子 1、两个线程与 `optimized` 引擎。以已有输出重新绘图时只需再次执行 `figures.sh` 和 `verify.R`。重新推断请使用空输出目录。

| 文件（相对于 `results/ATC2_example/`） | 内容 |
| --- | --- |
| `package/cnv/segments.tsv.gz` | 共识 CNV 区段 |
| `package/cnv/cell_segment_final.tsv.gz` | 逐细胞最终状态 |
| `package/cnv/clone_assignments.tsv.gz` | 细胞分类和克隆归属 |
| `package/cnv/cell_phylogeny.rds` | 交付的演化树 |
| `numbat/treeML_2.rds` | 第二轮完整细胞树 |
| `package/figures/` | 共识区段、克隆图谱和 CNV 全景图，各有 PDF 与 PNG |
| `package/run/manifest.json` | 运行状态与产物校验值 |

全新 Pixi 环境的验收生成 31 个共识区段和 3,979 条最终逐细胞区段状态，两轮均恢复了冻结参照的分类及克隆成员关系。`verify.R` 检查标签置换不变的克隆分区、两轮细胞树的 173 个叶标签、chr1:826206–248916897 缺失与图件签名。示例以可读的科学结果和完整交付为验收标准。

[英文图文教程](quickstart.md)提供 ATC2 的真实共识区段预览、判读和资源测量。
