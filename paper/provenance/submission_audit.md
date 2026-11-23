# HaploSwift v0.2 投稿前证据核查

## 当前验收基线

v0.2.7（`c48a4ca`）包含经核对的 22 臂正式性能记录。TNBC1 五对、SNU601 与 Melanoma 10K 各三对，Melanoma 2.5K、5K、7.5K、10K 均具备完整双轮阶段记录。v0.2.8 候选修复运行状态和参考版本校验，正式推断性能仍对应冻结提交 `036d995`。参见 [正式 Benchmark](../benchmarks/README.md)。

## 历史验收记录

以下段落保留各次核查当时的版本和运行进度。早期所述待完成规模及运行数以本页当前基线为准。


核查范围为 SNU601 独立 DNA 对照、Melanoma 节时归因及交付版本的后端复现。使用已归档的计量记录、图源和运行时哈希。手稿的主要结论可写为，HaploSwift 在已评估的负载中缩短完整推断时间、降低峰值内存，并在主要 CNV 和克隆推断结果上与 Numbat 保持高度一致。

## 独立 DNA 对照

Fig. 4e 的混淆矩阵给出各类别的完整计数，Fig. S4 给出三方窗口交集及筛选后的类别构成。在 28,683 个具有严格多数 DNA 状态的窗口中，8,755 个进入三方共同评价，占 30.52%。两套推断在这 8,755 个窗口的群体多数状态完全一致，因此以下指标适用于两套引擎。

| DNA 类别 | 共同窗口 | 正确匹配 | 召回率 | 在共同窗口中的占比 |
| --- | ---: | ---: | ---: | ---: |
| Gain | 6,100 | 5,874 | 96.30% | 69.67% |
| Loss | 378 | 174 | 46.03% | 4.32% |
| Baseline | 2,277 | 554 | 24.33% | 26.01% |

总体一致率为 75.41%（6,602/8,755），平衡准确率为 55.55%。在相同窗口中始终预测占多数的 gain，总体一致率为 69.67%，平衡准确率为 33.33%。建议在 Results 和 Fig. 4e 图注并列写出类别支持数、召回率、总体一致率、平衡准确率及多数类基线，沿用现有图版。独立 DNA 证据的比较单位是群体基因组窗口，适用于三方严格多数的交集。 [混淆矩阵](../figures/source/dna_confusion.tsv) · [汇总指标](../figures/source/dna_metrics.tsv) · [覆盖与类别组成](../figures/source/selection.tsv)

**Results 建议稿**

> On 8,755 jointly evaluable SNU601 windows, the two engines assigned identical majority CNV states and achieved 75.41% agreement with the independent DNA reference (balanced accuracy, 55.55%). Recall was 96.30% for gains (5,874/6,100), 46.03% for losses (174/378) and 24.33% for baseline windows (554/2,277). An all-gain prediction achieved 69.67% agreement and 33.33% balanced accuracy on the same windows.

## 节时归因

Fig. 3d 使用两轮日志的共同边界，分别计算种子树窗口与逐细胞 CNV 窗口的节时，剩余时间为端到端节时减去上述两项。在已完成的三组 Melanoma 10K 配对中，两项合计解释 98.3%、98.8% 和 98.9% 的总节时。2.5K 首对的两个窗口分别节约 10 秒和 452 秒，合计解释 84.8% 的 545.05 秒总节时。5K 配对已验收，两个窗口分别节约 211 秒和 935 秒，合计解释 93.5% 的 1,225.11 秒总节时。5K 第二轮建树事件数为官方 9、固定引擎 10，阶段差异按两套实际工作量解读。7.5K 等待配对验收。Peak PSS 及其峰值阶段另按内存记录报告。 [阶段图源](../figures/source/scaling_stages.tsv) · [逐臂端到端记录](../figures/source/scaling_arms.tsv)

Fig. S1 单独提供组件级证据。相同 625 细胞 worker 的复用回放减少 82.10% 的求积调用，完整 worker 耗时由 1,074.98 秒降至 369.68 秒，约 2.91×。同一 10K 距离输入的建树回放分别计量构树、复制或导出及读入、定根和评分。Methods 分别写出回放边界和端到端阶段边界。组件回放用于解释潜在机制，整引擎阶段差包含计算及数据交接的共同变化。 [625 细胞回放](../figures/source/worker.tsv) · [求积调用记录](../figures/source/fit.tsv) · [10K 构树回放](../figures/source/seed.tsv)

5K 端到端耗时由 2,218.52 秒降至 993.41 秒（2.233×），Peak PSS 由 33.13 GiB 降至 23.52 GiB（29.02%）。本规模有一组技术配对。 [5K 逐臂记录](../figures/source/scaling_arms.tsv)

**Results 建议稿**

> In the three 10,000-cell pairs, the seed-tree and per-cell CNV windows together accounted for 98.3–98.9% of the observed wall-time savings. Controlled replays independently quantified the reduction in PLN quadrature calls and the costs of seed-tree construction and data transfer.

## 软件交付与正式 Benchmark 后端

正式 Benchmark 使用引擎提交 `036d995d3f15606b04eaa3ceda416c9795c4a6a7`。交付候选 v0.2.4 对应审阅分支提交 `528d9510158d3a38425c1475bee4f079b7f93f8c`。核对 Git 树后，两版本的 `analysis/`、主 Pixi 锁文件和内嵌编译工具链锁文件内容一致。主 `pixi.toml` 仅变更项目版本字段。公开示例的实际配置为 `engine: fixed_v02`。 [审阅分支提交](https://github.com/Chen-Rongchen/HaploSwift/commit/528d9510158d3a38425c1475bee4f079b7f93f8c) · [ATC2 推断配置](https://github.com/Chen-Rongchen/HaploSwift/blob/528d9510158d3a38425c1475bee4f079b7f93f8c/examples/ATC2/infer.yaml)

核对原正式 Benchmark 的九个固定臂及全新 Pixi 环境运行的 ATC2 示例。两处归档中的六项运行时函数哈希和 CCPhylo 二进制哈希分别一致。正式九个固定臂的五项二进制哈希也逐项一致。独立安装的 ATC2 中，四项本地编译产物的文件哈希与正式运行不同，安装阶段登记各自的编译产物，启动时按本地登记复核。正式 Methods 可报告同一源码与锁定依赖下的固定后端，并为每个安装实例保留实际编译产物的完整性记录。以下发布前验收使用审阅分支的同树源码归档。 [冻结引擎函数清单](https://github.com/Chen-Rongchen/HaploSwift/blob/528d9510158d3a38425c1475bee4f079b7f93f8c/analysis/patches/fixed_v02/functions.tsv)

### 发布前安装验收

审阅分支源码提交 `1450227dc4da7086b74504ef5bbc20b8622e5428` 对应 Git 树 `1d3d12ef766803fea056c7277e652c7427101d2a`。以相同源码归档建立新的 Linux x86-64 Pixi 前缀，复用已校验的包下载，重新编译本地后端。记录的实际编译调用表明，C1、AGH40 和修正版 scistreer 使用 GCC 16.2.0、`-std=gnu++17` 与 `-O2`，PLN 积分复用使用锁定的 GCC 13.4.0 与 `-O2`。四项均使用 `-march=nocona` 和 `-mtune=haswell`。这些版本与正式运行环境核对一致。

AGH40 对两套高精度参照均通过 372/372 项，PLN 复用通过 32 条冻结拟合及逐位键、异常回退回归，修正版通过 NNI 节点及枝长检查。ATC2 的 173 个输入细胞完成两轮推断，分类、克隆分区、树叶集合、预期 chr1 缺失及六个图件的哈希均通过验收。运行时六项函数哈希与冻结清单一致。验收覆盖审阅分支的源码安装。公开 Release 的发布及资产核验仍待进行。

| 本次安装的产物 | SHA-256 |
| --- | --- |
| `scistreer.so` | `0b39bdfe74263ee27431a007c3a8664746f3ec2878c27bdec52c0673cda4e16f` |
| `p2_pln_agh` | `0561b9ce7b50443d45f057078fe3eac00f945a07e7e9b59d0cc514b57da78127` |
| `p1_c1` | `84e15b7e186932d996fc87b644503a677dad2ea0d68fc1a4b374ce846cb84f25` |
| `pln_fit_reuse` | `6e3def1c8c90da1559fb259f7a55e1f1fdcb1d8bafad1915421d7a8873289fd7` |
| `ccphylo` | `eb269f5020efd601cac9b0972df421b0dc77708ce434c914250715da213f13cc` |

### 正式 Release 的锁文件检查

检出待发布的提交，在仓库根目录执行两项一致性检查。主环境和 PLN 编译工具链均通过后，再开始安装与科学回归验收。[Pixi 命令文档](https://pixi.prefix.dev/latest/reference/cli/pixi/lock/)

```bash
pixi lock --check &&
  pixi lock --check --manifest-path analysis/patches/pln_fit_reuse/toolchain/pixi.toml
```

验收结束后，将两份锁文件与待发布的提交比较，确认安装和测试期间未发生变化。

```bash
git diff --exit-code HEAD -- \
  pixi.lock \
  analysis/patches/pln_fit_reuse/toolchain/pixi.lock
```

### 0.2.7 BAM 入口验收

使用已索引的 SNU601 STARsolo BAM，从 5,854 个计数列以 seed 1 抽取 1,200 个细胞并保留原顺序。公开 `run` 从等位计数开始，完成 22 条常染色体分相，共得到 453,330 条等位记录、35,330 个 SNP，转换后的表达 RDS 与原对象一致。优化后端完成两轮推断，分别得到 43 和 38 个共识区段，最终有 1,199 个可评价细胞，另 1 个标为 `NOT_EVALUATED`。两轮树均包含 1,200 个叶标签，两次 DNJ 调用成功。交付包的所需文件、哈希及图件来源通过核查。用同一配置再次运行时，八个阶段均复用检查点，输入 BAM 与索引保持原状。

### 0.2.7 ATC2 与发布流程

在全新 Linux x86-64 Pixi 环境中，从已校验的下载文件运行当前 `example-atc2`。两轮科学回归、交付包校验和六个图件全部通过。最终 manifest 记录 `optimized`、内部实现 `fixed_v02`、HaploSwift `0.2.7` 和 Numbat `1.5.2`。两份锁文件均通过一致性检查。正式图源与归档的 22 臂性能记录一致，四个 Melanoma 规模都已有两轮数据。

GitHub 的 Verify 工作流为提交与 PR 运行轻量检查。维护者可手动启动发布验收，也可在 `main` 以 `release: ` 开头的提交标题触发。显式触发草稿时，工作流通过后以已验收的提交创建 GitHub Release 草稿和版本标签，纳入图件包、ATC2 预览和校验清单。发布说明见 [0.2.7 Release notes](https://github.com/Chen-Rongchen/HaploSwift/blob/c48a4cabbd486862ac6fdb673543ad577ce7dbb5/paper/provenance/release_notes.md)。
