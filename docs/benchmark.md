# Benchmark

The formal comparison used official Numbat 1.5.2 and the frozen HaploSwift inference engine at `036d995d3f15606b04eaa3ceda416c9795c4a6a7`. Each pair received identical expression counts, phased allele counts and cell lists, with 16 threads and seed 1. TNBC1 had five pairs after the prespecified extension; SNU601 and Melanoma 10K each had three.

| Dataset | Cells | Pairs | Median wall time, Numbat / HaploSwift (min) | Speedup | Peak PSS reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| TNBC1 | 1,097 | 5 | 9.39 / 5.88 | 1.597× | 17.29% |
| SNU601 | 5,854 | 3 | 35.32 / 16.18 | 2.182× | 25.33% |
| Melanoma 10K | 10,000 | 3 | 106.37 / 35.39 | 3.006× | 31.02% |

Speedups are ratios of the engines' median complete inference wall times. Memory reductions use the Numbat median process-tree peak PSS as the denominator. Complete inference starts from the prepared inputs and includes writing inference outputs. STARsolo, pileup, phasing, export and plotting are outside this timing window. Peak PSS is sampled and reported in GiB. The independently measured cgroup peak is reported in decimal GB.

A separate Melanoma scaling experiment covers 2.5K, 5K, 7.5K and 10K cells. The two engines also differ in fine-grained cell-tree topology on some inputs. CNV, clone and tree comparisons are reported in the [figure data](../paper/figures/README.md). The [reproduction record](../paper/benchmarks/README.md) lists run order, frozen input hashes and archive availability.
