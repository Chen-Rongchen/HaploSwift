# HaploSwift

[English](README.md) · [版本记录](CHANGELOG.md)

HaploSwift 从单细胞 RNA 测序数据推断等位基因感知的拷贝数、细胞分类、克隆和演化树。可以从表达计数和分相等位计数直接推断，也可以从 10x Chromium 3′ v2 双端 FASTQ 开始。

## 快速上手

在 Linux x86-64 安装 [Pixi](https://pixi.sh/)，从仓库根目录开始。ATC2 阳性示例使用作者提供的表达计数和分相等位计数。

```bash
git clone https://github.com/Chen-Rongchen/HaploSwift.git
cd HaploSwift
pixi install
pixi run smoke
pixi run example-atc2
```

结果写入 `results/ATC2_example/`。首次运行需要联网获取输入与参考文件。系统工具、输入来源及预期结果见 [ATC2 使用手册](docs/atc2_quick_start.md)。

## 选择输入起点

| 已有输入 | 命令 | 配置 |
| --- | --- | --- |
| 10x 3′ v2 FASTQ | `haploswift run` | [FASTQ 示例](configs/examples/snu601.yaml) |
| 带索引 BAM、表达计数 RDS 和条码 | `haploswift run` | [BAM 示例](configs/examples/bam.yaml) |
| 表达及分相等位计数 RDS 和条码 | `haploswift infer` | [直接推断示例](configs/examples/infer.yaml) |

参见[工作流手册](docs/fastq_workflow.md)安装优化后端、准备参考并运行。示例显式选择 `engine: optimized`。查看命令可运行 `pixi run haploswift --help`。

## 测试与复现

| 命令 | 用途 |
| --- | --- |
| `pixi run test` | 运行检查点、交付表和内存采样单元测试 |
| `pixi run test-native` | 用锁定的编译工具链检查 PLN 积分复用 |
| `pixi run verify-atc2` | 核对已有 ATC2 科学产物 |
| `pixi run plot-paper` | 从当前版本的图源 TSV 重绘论文图件 |

主运行环境由根目录的 `pixi.lock` 锁定。PLN 复用编译器由 [工具链锁](analysis/patches/pln_fit_reuse/toolchain/pixi.lock) 单独固定。

## 论文与贡献

- [论文图件复现](paper/figures/README.md)提供绘图脚本、图源 TSV 和指标定义。
- [版本记录](CHANGELOG.md)说明用户可见变动和兼容范围。
- 引用信息见 [CITATION.cff](CITATION.cff)。贡献时将单项功能、修复和文档改动分别提交，采用简短标题，如 `feat(examples): 增加 ATC2 科学验收`、`docs: 说明论文图件重绘`。

- [正式 Benchmark](docs/benchmark.md) · [输入来源及复现记录](paper/benchmarks/README.md) · [ATC2 图文教程](docs/quickstart.md)
