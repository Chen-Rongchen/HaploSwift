# HaploSwift v0.2 pre-submission evidence audit

## Validation baseline

v0.2.7 (`c48a4ca`) includes the validated 22-arm benchmark. TNBC1 has five pairs, SNU601 and Melanoma 10K have three each, and all four Melanoma scales have two complete rounds of stage timings. The v0.2.8 candidate fixes run status and reference-build validation. Formal inference performance uses the frozen commit `036d995`. See the [formal benchmark](../benchmarks/README.md).

## Historical validation notes

These notes record the versions and run status at each review. Use the baseline above for the final set of runs and scales.


The audit covered the independent SNU601 DNA comparison, Melanoma time savings and reproducibility of the release backend. It used archived measurements, figure source tables and runtime hashes. Across the measured workloads, HaploSwift shortened complete inference and reduced peak memory with high agreement in the main CNV and clone outputs.

## Independent DNA comparison

The confusion matrix then labeled Fig. 4e gives class counts. Fig. S4 gives the three-way evaluation set and retained class composition. Of the 28,683 windows with a strict DNA majority, 8,755 were jointly evaluable, or 30.52%. Both engines assigned identical population majority states across those windows.

| DNA class | Joint windows | Correct calls | Recall | Share of joint windows |
| --- | ---: | ---: | ---: | ---: |
| Gain | 6,100 | 5,874 | 96.30% | 69.67% |
| Loss | 378 | 174 | 46.03% | 4.32% |
| Baseline | 2,277 | 554 | 24.33% | 26.01% |

Overall agreement was 75.41% (6,602/8,755) and balanced accuracy was 55.55%. Predicting gain throughout gave 69.67% agreement and 33.33% balanced accuracy. The comparison unit is the population genomic window. Results apply to windows with a strict majority in all three sources. [Confusion matrix](../figures/source/dna_confusion.tsv) · [Summary metrics](../figures/source/dna_metrics.tsv) · [Coverage and composition](../figures/source/selection.tsv)

**Suggested Results text at the time of review**

> On 8,755 jointly evaluable SNU601 windows, the two engines assigned identical majority CNV states and achieved 75.41% agreement with the independent DNA reference (balanced accuracy, 55.55%). Recall was 96.30% for gains (5,874/6,100), 46.03% for losses (174/378) and 24.33% for baseline windows (554/2,277). An all-gain prediction achieved 69.67% agreement and 33.33% balanced accuracy on the same windows.

## Attribution of time savings

Fig. 3d uses common log boundaries in both rounds to measure seed-tree and per-cell CNV savings. Remaining savings are total savings minus these two components. Together the windows explain 98.3%, 98.8% and 98.9% across the three 10K pairs. For the first 2.5K pair, they saved 10 and 452 seconds, or 84.8% of 545.05 seconds. At 5K they saved 211 and 935 seconds, or 93.5% of 1,225.11 seconds. The 5K round 2 trees used nine events in Numbat and ten in HaploSwift. The 7.5K pair was pending at this review. Peak PSS and its stage are reported in the memory records. [Stage records](../figures/source/scaling_stages.tsv) · [Per-arm timings](../figures/source/scaling_arms.tsv)

The component evidence then labeled Fig. S1 included a 625-cell worker replay. Integral reuse cut calls by 82.10%, and total worker time fell from 1,074.98 to 369.68 seconds (2.91×). The 10K distance replay timed tree construction, matrix copying or export, and reading, rooting and scoring separately. Methods distinguish replay boundaries from complete-inference stage boundaries. [Worker replay](../figures/source/worker.tsv) · [Integral call counts](../figures/source/fit.tsv) · [Tree replay](../figures/source/seed.tsv)

The single 5K pair ran in 2,218.52 and 993.41 seconds (2.233×). Peak PSS fell from 33.13 to 23.52 GiB (29.02%). [5K per-arm records](../figures/source/scaling_arms.tsv)

**Suggested Results text at the time of review**

> In the three 10,000-cell pairs, the seed-tree and per-cell CNV windows together accounted for 98.3–98.9% of the observed wall-time savings. Controlled replays independently quantified the reduction in PLN quadrature calls and the costs of seed-tree construction and data transfer.

## Software delivery and the formal benchmark backend

The formal benchmark used `036d995d3f15606b04eaa3ceda416c9795c4a6a7`. Release candidate v0.2.4 used review commit `528d9510158d3a38425c1475bee4f079b7f93f8c`. The two trees had identical `analysis/` files and both Pixi locks. The main `pixi.toml` differed only in its version field. The example selected `engine: fixed_v02`. [Review commit](https://github.com/Chen-Rongchen/HaploSwift/commit/528d9510158d3a38425c1475bee4f079b7f93f8c) · [ATC2 configuration](https://github.com/Chen-Rongchen/HaploSwift/blob/528d9510158d3a38425c1475bee4f079b7f93f8c/examples/ATC2/infer.yaml)

In the nine formal fixed arms and the clean ATC2 run, the six runtime function hashes matched and the CCPhylo binary hash matched. All five binary hashes agreed across the nine formal arms. Four locally compiled ATC2 binaries differed from the formal-run binaries. The installer recorded the local hashes and startup checked them. This audit used the archived review-branch source and its locked dependencies. [Frozen function manifest](https://github.com/Chen-Rongchen/HaploSwift/blob/528d9510158d3a38425c1475bee4f079b7f93f8c/analysis/patches/fixed_v02/functions.tsv)

### Pre-release installation validation

Review commit `1450227dc4da7086b74504ef5bbc20b8622e5428` identified tree `1d3d12ef766803fea056c7277e652c7427101d2a`. A clean Linux x86-64 Pixi prefix reused verified package downloads and rebuilt the backend. C1, AGH40 and patched scistreer used GCC 16.2.0 with `-std=gnu++17` and `-O2`. PLN reuse used locked GCC 13.4.0 with `-O2`. All four used `-march=nocona` and `-mtune=haswell`, matching the formal benchmark environment.

AGH40 passed all 372 evaluations against both high-precision references. PLN reuse passed 32 frozen fits, bitwise key checks and fallback regressions. The scistreer patch passed its NNI node and branch-length checks. ATC2 completed two rounds on 173 cells. Classifications, clone partitions, leaf sets, the expected chr1 loss and six figure hashes passed. All six function hashes matched the frozen manifest. This review validated installation from source.

| Installation artifact | SHA-256 |
| --- | --- |
| `scistreer.so` | `0b39bdfe74263ee27431a007c3a8664746f3ec2878c27bdec52c0673cda4e16f` |
| `p2_pln_agh` | `0561b9ce7b50443d45f057078fe3eac00f945a07e7e9b59d0cc514b57da78127` |
| `p1_c1` | `84e15b7e186932d996fc87b644503a677dad2ea0d68fc1a4b374ce846cb84f25` |
| `pln_fit_reuse` | `6e3def1c8c90da1559fb259f7a55e1f1fdcb1d8bafad1915421d7a8873289fd7` |
| `ccphylo` | `eb269f5020efd601cac9b0972df421b0dc77708ce434c914250715da213f13cc` |

### Release lock-file checks

From the release checkout, check the main and PLN compiler lock files before installation and scientific regression tests. [Pixi command documentation](https://pixi.prefix.dev/latest/reference/cli/pixi/lock/)

```bash
pixi lock --check &&
  pixi lock --check --manifest-path analysis/patches/pln_fit_reuse/toolchain/pixi.toml
```

After validation, compare the two lock files with the release commit.

```bash
git diff --exit-code HEAD -- \
  pixi.lock \
  analysis/patches/pln_fit_reuse/toolchain/pixi.lock
```

### 0.2.7 BAM input validation

The run used an indexed SNU601 STARsolo BAM and a seed-1 subset of 1,200 of the 5,854 count columns in their original order. The public CLI started at allele counting and phased 22 autosomes, producing 453,330 allele records at 35,330 SNPs. The converted expression RDS matched the original. Optimized inference completed two rounds with 43 and 38 consensus intervals. The final run evaluated 1,199 cells and marked one `NOT_EVALUATED`. Both trees contained 1,200 tips and both DNJ calls succeeded. Required files, hashes and figure provenance passed. All eight stages resumed from checkpoints on a repeat run with the same configuration and unmodified BAM and index.

### 0.2.7 ATC2 and release workflow

The ATC2 example ran in a clean Linux x86-64 Pixi environment with verified downloads. Scientific outputs for both rounds, package integrity and six figures passed. The manifest recorded `optimized`, internal implementation `fixed_v02`, HaploSwift `0.2.7` and Numbat `1.5.2`. Both locks passed. The formal figure tables matched the 22 archived arms, including two complete rounds at each Melanoma scale.

The Verify workflow ran smoke checks on pushes and pull requests. A maintainer could start release validation manually or with a `release: ` commit on `main`. After validation it could create a draft release and tag with the figure bundle, ATC2 preview and checksums. [0.2.7 release notes](https://github.com/Chen-Rongchen/HaploSwift/blob/c48a4cabbd486862ac6fdb673543ad577ce7dbb5/paper/provenance/release_notes.md)
