# Standalone inference core

The development package `haploswiftCore` accepts a gene-by-cell count matrix and phased, per-cell allele counts. It uses the Numbat 1.5.2 statistical model and exposes the two-round inference function in its own R namespace. The `haploswift run` and `haploswift infer` commands continue to use the backend selected in their configuration. The independent entry point is `haploswiftCore::run_haploswift()`. The earlier development entry point `run_numbat()` remains an alias for existing replay drivers. The public v0.2.9 benchmark and its inference environment are documented in [Benchmark replay](benchmark_replay.md).

From the repository root on Linux x86-64, install the standalone environment and package:

```bash
pixi run --locked --manifest-path analysis/core/pixi.toml install-core
pixi run --locked --manifest-path analysis/core/pixi.toml R
```

For the CLI, set the top-level YAML field `engine: standalone`. For a prepared-input configuration file `prepared.yaml` with count and allele RDS files and a cell list, run the following command from the repository root.

```bash
pixi run --manifest-path analysis/core/pixi.toml --locked haploswift run --config prepared.yaml
```

Use the input fields in [the prepared-input example](../configs/examples/infer.yaml). For BAM or FASTQ, use the corresponding [workflow configuration](fastq_workflow.md) with the same engine setting. The infer checkpoint and exported manifest record the installed core version. Existing configurations can select their recorded backends for historical comparisons.

The installer builds the GPL-3 scistreer dependency with the NNI branch-length patch, builds the packed distance reader with CCPhylo 0.9.2, and compiles the likelihood kernels. The core passes the lower triangle of the full distance matrix to the external tree builder as native doubles. Set `HS_CORE_CCPHYLO` to a standard CCPhylo executable to select the text interface. The PLN fit uses the same GCC 13.4 toolchain as the benchmark. Run the R session in this environment to load the matching dependencies.

```r
counts <- readRDS("counts.rds")
alleles <- as.data.frame(readRDS("alleles.rds"))
set.seed(1)
haploswiftCore::run_haploswift(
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

The optional `ncores_exp` and `ncores_hmm` arguments set the worker counts for per-cell expression posteriors and grouped HMMs (including retests), respectively. Both default to `ncores`. For example, use `ncores = 16, ncores_exp = 8, ncores_hmm = 2` to limit these two stages independently. The run log records both settings.

Cell identifiers in both inputs must refer to the same cells. The function writes consensus intervals, posterior tables and trees for each completed round. For the bundled help on parameters and outputs, run `help("run_haploswift", package = "haploswiftCore")`. The upstream source archive is `numbat_1.5.2.tar.gz`, SHA-256 `be989544a6ab808d4395fdc251d47a688d8e1a6bde48422b6aa4d60f6c09d748`. The package retains the upstream authors and license in `inst/upstream`. Component licenses and notices are listed in [Third-party notices](../THIRD_PARTY_NOTICES.md).
