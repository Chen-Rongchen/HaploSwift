# Standalone inference core

The R package `haploswiftCore` accepts a gene-by-cell count matrix and phased, per-cell allele counts. It uses the Numbat 1.5.2 statistical model and exposes the two-round inference function in its own R namespace. The `haploswift run` and `haploswift infer` commands use this package by default. The independent entry point is `haploswiftCore::run_haploswift()`. The earlier development entry point `run_numbat()` remains an alias for existing replay drivers. The public v0.2.9 benchmark and its inference environment are documented in [Benchmark replay](benchmark_replay.md).

From the repository root on Linux x86-64, install the standalone environment and package:

```bash
pixi run --locked install-core
pixi run --locked R
```

For a prepared-input configuration file `prepared.yaml` with count and allele RDS files and a cell list, run the following command from the repository root.

```bash
pixi run --locked haploswift run --config prepared.yaml
```

Use the input fields in [the prepared-input example](../configs/examples/infer.yaml). For BAM or FASTQ, use the corresponding [workflow configuration](fastq_workflow.md). The infer checkpoint and exported manifest record the installed core version. Existing configurations can select their recorded backends for historical comparisons.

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

In YAML, set `resources.stage_workers` to override the worker limits for a particular inference round or the final clone summary. For example:

```yaml
resources:
  threads: 16
  stage_workers:
    round1:
      expression: 8
      hmm: 2
    round2:
      subtree_bulk: 2
      clone_bulk: 1
      expression: 2
      hmm: 1
    final:
      clone_bulk: 2
      hmm: 1
```

In R, pass the same nested structure to `stage_workers` as named lists. The round keys also accept `distance`, `tree` and `nni` for pairwise distance calculation, neighbor joining and tree search. Each setting limits workers in that stage. A group calculation can use fewer workers when there are fewer tasks.

Cell identifiers in both inputs must refer to the same cells. The function writes consensus intervals, posterior tables and trees for each completed round. For the bundled help on parameters and outputs, run `help("run_haploswift", package = "haploswiftCore")`. The upstream source archive is `numbat_1.5.2.tar.gz`, SHA-256 `be989544a6ab808d4395fdc251d47a688d8e1a6bde48422b6aa4d60f6c09d748`. The package retains the upstream authors and license in `inst/upstream`. Component licenses and notices are listed in [Third-party notices](../THIRD_PARTY_NOTICES.md).

## Second-round expression inference in the 0.3.3 candidate

The standalone core uses the likelihood scorer from hahmmr. In round two, it
starts a separate R session for single-cell expression posteriors. The new
session forks the configured expression workers from a smaller R heap. The
parent waits and resumes allele and joint inference after reading the result.
The child uses the same package installation, reference assignments and random
number stream. The first round and the per-stage worker settings are unchanged.

Allow temporary disk space in the output directory for the uncompressed
input and result RDS files. The parent removes its private temporary directory
on return or on a handled error. A forced termination can leave a directory
with a name beginning with .round2-. Check that the job has stopped before
removing any leftover files.

Use the [desktop](../configs/examples/resources_28GiB.yaml) or
[workstation](../configs/examples/resources_64GiB.yaml) example to configure
threads. Use the scheduler to set the CPU affinity, memory ceiling and swap
policy. Measure elapsed time from the parent and memory across the complete
process group, including the child R session. Earlier stages such as bulk
HMM evaluation can still set the memory peak.
