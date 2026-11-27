# Changelog

## 0.2.9 (2026-11-28)

- Compute CNV burden from physical interval unions by cell and chromosome. Write the cell-segment state table once.
- Verify data-only and full deliveries. Exclude self-referential manifest hashes and preserve artifact provenance.
- Deliver inference outputs according to the recorded status and completed round. Log supported numerical fallbacks while retaining the strict benchmark contract in benchmark mode.
- Check allele-likelihood and PLN depth boundaries. Quote upstream paths and propagate pileup and Eagle2 failures.
- Pin R 4.4.3 and Numbat 1.5.2. Seal optimized binaries and sample process-tree PSS by process identity.
- Add regression tests and reproducible r70 figure rendering to CI. The formal benchmark retains the original run commit `036d995` and equivalent archived source `2dc78fa`.

## 0.2.8 交付候选（2026-11-23）

- 推断现在记录 LLR 或 entropy 过滤后的 `NO_CNV` 状态，跳过完整两轮检查、导出和绘图，保留可恢复的运行状态。进程出错仍返回失败。
- FASTQ、BAM 和已分相输入统一校验参考基因组，只接受 GRCh38/hg38。
- 提供冻结源码快照、正式队列与汇总入口。图源整理要求 22 臂验收及四个规模的完整双轮数据，核验后整体替换。补充输出字段说明与 Melanoma 图件标签。
- 图源整理显式校验运行状态列。重放初始三对时保留原九列及追加判据。

## 0.2.7 交付候选（2026-11-23）

- 公开 `run` 增加索引 BAM、表达计数 RDS 和条码清单入口，在 BAM 上完成等位计数、分相、推断和交付。
- 公开示例显式选择 `optimized`。优化模式沿用冻结引擎内部标识 `fixed_v02`，旧配置省略 `engine` 时继续使用 `standard`。
- 将优化后端安装与 ATC2 数据获取分开，修复直接推断示例的 YAML，迁移论文与历史 Benchmark 资料，并注明 scistreer 补丁许可。
- 推断检查点及交付清单登记实际引擎和软件版本。补齐双语导航、ATC2 图文教程、五对 TNBC1 正式图源和 Release 验收流程。

## 0.2.6 交付候选（2026-11-23）

- 使用 Pixi 默认方式安装和运行，简化示例、测试、论文重绘和编译工具链的入口。两份依赖锁随版本提交，正式 Benchmark 结果对应冻结引擎 `036d995`。

## 0.2.5 交付候选（2026-11-23）

- 增加 Pixi 安装自检、单元与原生回归测试、ATC2 阳性示例及论文重绘任务，简化 README 上手命令。影响范围为任务入口和交付文档。正式 Benchmark 使用冻结引擎 `036d995` 及原有依赖锁。

## 0.2.4 交付候选（2026-11-22）

- Fig. 2 读取追加结果前核对四臂验收标记、汇总签名和配对编号。影响范围为论文图源整理，正式 Benchmark 的推断引擎固定在 `036d995`。
## 0.2.3 交付候选（2026-11-22）

- Fig. 3 只在每个计划规模具备完整两轮配对测量时出正式图。打包时核对本次渲染的 PDF 与规模输入的哈希。
- Fig. 2 支持按协议追加的 TNBC1 五对汇总。Fig. 4a 显示后验区段比较分母，Fig. S2 改善克隆编号可读性。改动限于论文图件与复现说明。
## 0.2.2 交付候选（2026-11-22）

- 提供 ATC2 公开阳性示例、可复算的输入准备、图件登记和两轮科学回归。影响范围为示例、README 与文档入口。
- 提供论文绘图脚本与图源 TSV，供锁定环境内复现。

## 0.2.1 开发候选（2026-11-22）

- 为正式对照的公开 infer 入口增加固定执行配置。隔离安装 scistreer 1.2.0 枝长修正版，并在加载 Numbat 时核对实际导入的函数签名。沿用已验收的稀疏表示、短命子进程导出和 DNJ，记录实际内核与两轮导出。

固定候选通过独立 Pixi 工作区安装。使用锁定的官方 scistreer 源码包与已验收的 CCPhylo 程序运行 `pixi run bash analysis/patches/fixed_v02/install.sh 路径/scistreer_1.2.0.tar.gz 路径/ccphylo`。安装阶段预热并登记本机数值动态库。公开推断配置使用 `engine: fixed_v02`，在全新输出目录执行。运行时核对 Numbat 导入的函数及编译产物，保存导出子进程信息，回退或两轮交付缺失时退出失败。

## 0.2.0 开发版（2026-11-21）

- 在公开 `run` 和 `infer` 配置的顶层增加 `pln_fit: reuse`。默认的 `reference` 使用原始细胞拟合；分别选择 HMM 和固定状态 PLN 积分的原有方式继续适用。
- 单次细胞拟合按观测计数和参考值二进制位建立索引。每次目标求值都按当前 μ、σ 使用来自 hahmmr 1.0.0 的原始一元 Rdqags 例程，对每个不同输入求积一次，然后按原基因顺序逐项累加。固定细胞深度和参考值只在该次拟合内使用，拟合结束即释放。优化器、初值和边界沿用原实现。
- 全零、缺失和非有限等旧路径输入走原始拟合。参考向量短于计数时明确报错，避免上游 C++ 按计数长度越界读取。复用内核的执行错误会记录原因并用原始拟合重试该细胞，原始错误继续传递。选用复用但内核无法编译时启动失败，可显式选择 `reference`。收敛码 52 的原拟合语义沿用。
- 在输入质控和推断耗时表中记录选择；切换后端时失效推断及下游检查点，历史原始拟合可按原签名恢复。

- 复用后端在 profile 目录记录分 worker 拟合路由及本次运行的 `pln_fit_summary.tsv`。成功复用拟合的计数来自实际执行求积的位置，复用率为避免次数除以原顺序应有的求积次数。回退调用单独计数，上游黑箱及中途失败的积分总数记为未知。
- 一元积分摘自 [hahmmr 1.0.0](https://github.com/kharchenkolab/hahmmr) 的 poilog.cpp，Copyright 2023 hahmmr authors，按 MIT 许可使用（授权条款见仓库 LICENSE）。积分异常时先释放工作数组再传播原始错误。
- 可选内核由独立的 Pixi 锁定编译环境 GCC/G++ 13.4.0 构建。初次编译按锁文件安装工具链，其余计算内核仍使用原环境。该隔离来自真实回归：同一份原生复用实现用主环境 GCC 16.2.0 编译后，SNU601 第 22 个冻结拟合的 μ、σ 失去逐位一致性，换回验收编译器后 64 个拟合全部通过。

## 0.1.1（2026-11-19）

- FASTQ 流程导出分相等位计数 RDS，并将缺少分相证据的细胞标记为 `NOT_EVALUATED`。导出检查点记录解析后的两个 RDS 路径。
- 补充 Pixi 跳过 Conda 后置安装脚本时的 Bioconductor 注释数据安装步骤。

SNU601 使用 0.1.0 从原始 FASTQ 完成计算，随后用 0.1.1 恢复并验收交付，最终计入 5,851 个已评价细胞和 3 个 `NOT_EVALUATED` 细胞。完整运行计时对应 0.1.0。

## 0.1.0（2026-11-18）

- 新增 `run`、`infer` 和 `export` 命令，以及包含 STAR、cellsnp-lite、Eagle2 和 Numbat 的锁定 Linux 环境。
- 10x Chromium 3′ v2 FASTQ 流程采用检查点、C1 等位 HMM 和 AGH40 泊松对数正态后端。
- 提供结果清单、逐细胞 CNV、克隆图表、可移植示例及 SNU601 三臂 Benchmark。该版本的公开工作流覆盖 FASTQ 和已准备的推断输入。
