# Standalone inference core

The development package `haploswiftCore` accepts a gene-by-cell count matrix and phased, per-cell allele counts. It uses the Numbat 1.5.2 statistical model and exposes the two-round inference function in its own R namespace. The public v0.2.9 benchmark and its inference environment are documented in [Benchmark replay](benchmark_replay.md).

From the repository root on Linux x86-64, install the standalone environment and package:

```bash
pixi run --locked --manifest-path analysis/core/pixi.toml install-core
pixi run --locked --manifest-path analysis/core/pixi.toml R
```

The installer builds the patched scistreer dependency, installs CCPhylo and compiles the likelihood kernels. The PLN fit uses the same GCC 13.4 toolchain as the benchmark. Run the R session in this environment to load the matching dependencies.

```r
counts <- readRDS("counts.rds")
alleles <- as.data.frame(readRDS("alleles.rds"))
set.seed(1)
haploswiftCore::run_numbat(
    count_mat = counts,
    lambdas_ref = haploswiftCore::ref_hca,
    df_allele = alleles,
    genome = "hg38",
    t = 1e-5,
    ncores = 16,
    ncores_nni = 16,
    plot = FALSE,
    out_dir = "haploswift_results"
)
```

Cell identifiers in both inputs must refer to the same cells. The function writes consensus intervals, posterior tables and trees for each completed round. For the bundled help on parameters and outputs, run `help("run_numbat", package = "haploswiftCore")`. The upstream source archive is `numbat_1.5.2.tar.gz`, SHA-256 `be989544a6ab808d4395fdc251d47a688d8e1a6bde48422b6aa4d60f6c09d748`. The package retains the upstream authors and license in `inst/upstream`. Component licenses and notices are listed in [Third-party notices](../THIRD_PARTY_NOTICES.md).
