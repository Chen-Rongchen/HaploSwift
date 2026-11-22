# HaploSwift

HaploSwift 从单细胞 RNA 测序数据推断等位基因感知的拷贝数、细胞分类、克隆和演化树。可以从表达计数和分相等位计数直接推断，也可以从 10x Chromium 3′ v2 双端 FASTQ 开始。

## 快速上手

在 Linux x86-64 安装 [Pixi](https://pixi.sh/)，从仓库根目录运行真实的 ATC2 阳性示例。

```bash
pixi install --locked
bash examples/ATC2/fetch.sh
pixi run --locked bash examples/ATC2/install_backend.sh
pixi run --locked Rscript --vanilla examples/ATC2/prepare.R
pixi run --locked haploswift infer --config examples/ATC2/infer.yaml
pixi run --locked bash examples/ATC2/figures.sh
pixi run --locked Rscript --vanilla examples/ATC2/verify.R
```

结果写入 `results/ATC2_example/`。示例的输入来源、可重复绘图及预期结果见 [ATC2 使用手册](docs/atc2_quick_start.md)。

## 其他入口

- 已准备好 counts 和 phased allele counts 时，使用 `haploswift infer`，配置见 [RDS 示例](configs/examples/infer.yaml)。
- 从 FASTQ 开始时，使用 `haploswift run`，参见 [参考文件和 SNU601 复现说明](docs/reproducibility.md)。
- 使用 `pixi run --locked haploswift --help` 查看命令。仓库中的命令、输入和输出均以工作目录或仓库根目录为基准。

## 论文与贡献

- [论文图件复现](figures/v02_paper/README.md)提供绘图脚本、图源 TSV 和指标定义。
- [版本记录](docs/CHANGELOG.md)说明用户可见变动和兼容范围。
- 引用信息见 [CITATION.cff](CITATION.cff)。贡献时将单项功能、修复和文档改动分别提交，采用简短标题，如 `feat(examples): 增加 ATC2 科学验收`、`docs: 说明论文图件重绘`。
