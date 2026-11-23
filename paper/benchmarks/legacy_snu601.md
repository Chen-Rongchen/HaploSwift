# SNU601 历史三臂推断 Benchmark

本记录对应早期 G4-A 单次对照。三臂使用相同 SNU601 表达和分相计数、16 核以及独立的输出目录。正式论文三数据集配对 Benchmark 的结果见[论文图源](../figures/README.md)。[FASTQ 与 BAM 工作流](../../docs/fastq_workflow.md)说明怎样准备或获取推断输入。

## 注释数据

如果标准引擎所在 Pixi 环境因跳过 Conda 安装后脚本而缺少 `GenomeInfoDbData`，可安装与锁文件一致的数据版本。

```bash
curl -fL -o GenomeInfoDbData_1.2.13.tar.gz \
  https://bioconductor.org/packages/3.20/data/annotation/src/contrib/GenomeInfoDbData_1.2.13.tar.gz
echo '8798e58b89d84d9fa6a85f2191704668  GenomeInfoDbData_1.2.13.tar.gz' | md5sum -c -
pixi run R CMD INSTALL GenomeInfoDbData_1.2.13.tar.gz
```

## 运行与核对

用历史同源推断输入和条码所在目录替换 `run`。逐臂运行脚本保存 `arm_provenance.txt`、`time_v.txt` 和五秒间隔的整树 PSS。复算输入时先核对矩阵维度、细胞及变异键。

```bash
run=results/snu601
benchmark=results/snu601-benchmark
for arm in A B C; do
  bash paper/benchmarks/g4a_run_arm.sh "$arm" "$run" "$benchmark" || exit
  pixi run python paper/benchmarks/g4a_verify_arm.py \
    "$arm" "$benchmark/g4a_$arm" || exit
done
pixi run Rscript paper/benchmarks/g4a_compare.R "$benchmark"
```

| 臂 | HMM | 似然 | Wall (s) | Peak PSS (GiB) |
| --- | --- | --- | ---: | ---: |
| A | Numbat 参照 | 原实现 | 2,376 | 50.39 |
| B | C1 | 原实现 | 2,272 | 50.86 |
| C | C1 | AGH40 | 1,872 | 43.09 |

当时的表达矩阵为 24,618 基因 × 5,854 细胞。分相等位计数有 1,557,001 行、86,605 个 SNP、5,851 个细胞。三臂的 41 条共识区段坐标和状态、细胞恶性分类及匹配标签后的克隆成员一致。C 臂相对 A 臂节时 21.2%（1.269×）。单次测量的 43.09 GiB 对应推断阶段的整树 PSS。
