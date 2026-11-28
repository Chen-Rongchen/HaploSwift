# Replay the formal benchmark

The formal benchmark used the optimized engine at `036d995d3f15606b04eaa3ceda416c9795c4a6a7` and upstream Numbat 1.5.2. Archive commit `2dc78fa` contains the identical source tree, `808f1a33f9366cddcbef577ce170df59424cf80d`. See [the replay directory](../paper/benchmarks/replay) for the source archive and per-file SHA-256 manifest.

## Prepare two independent environments

Obtain the [frozen source tree](https://github.com/Chen-Rongchen/HaploSwift/tree/2dc78fa01711c77d7bea885f43ad5bb06ce90980) or extract an archive from the original benchmark commit into `inputs/HaploSwift-036d995`. Run the commands below from the current repository root.

```bash
mkdir -p inputs/official inputs/official-packages
cp paper/benchmarks/replay/official-pixi.toml inputs/official/pixi.toml
cp inputs/HaploSwift-036d995/pixi.lock inputs/official/
(cd inputs/HaploSwift-036d995 && sha256sum --check ../../paper/benchmarks/replay/SOURCE_FILES_SHA256SUMS)
```

Place the source archives for [hahmmr 1.0.0](https://cran.r-project.org/package=hahmmr), [scistreer 1.2.0](https://cran.r-project.org/src/contrib/Archive/scistreer/) and [Numbat 1.5.2](https://cran.r-project.org/src/contrib/Archive/numbat/) in `inputs/official-packages`. The installer verifies the archives, builds the three unmodified packages in a separate R library and records runtime signatures.

```bash
bash paper/benchmarks/replay/build_official.sh inputs/official inputs/official-packages
```

In the frozen HaploSwift checkout, run `pixi install` and then `pixi run bash analysis/patches/fixed_v02/install.sh SCISTREER_TARBALL CCPHYLO_BINARY`. Pass the same scistreer source archive and the `bin/ccphylo` executable from Bioconda `ccphylo-0.9.2-h118bc1c_0`. The script verifies their SHA-256 hashes and the patch hash. See the [current backend installer](../analysis/scripts/install_optimized.sh) for the download and extraction commands. Install both environments before timing.

## Replay the frozen schedule

Download the four files from the [Zenodo benchmark record](https://doi.org/10.5281/zenodo.24619448). Run `sha256sum -c BENCHMARK_ARCHIVE_SHA256SUMS` in the download directory. Extract `HaploSwift_benchmark_frozen_inputs.tar.gz` under `inputs/` to place the nine frozen files in `inputs/frozen_inputs` with the relative paths in [inputs.tsv](../paper/benchmarks/records/inputs.tsv).

```bash
pixi run python paper/benchmarks/replay/benchmark.py run \
  --source inputs/HaploSwift-036d995 \
  --official inputs/official --inputs inputs/frozen_inputs \
  --output results/benchmark_replay --scaling
```

Replay requires Linux x86-64, a systemd user session, cgroup v2 and numactl. The original run used NUMA node 0 and CPUs 16–31, with a 180 GiB cgroup limit for each arm and swap disabled. Use `--first-cpu` and `--numa` to select 16 consecutive logical CPUs on one node on another host. Record the hardware and binary signatures for that comparison. Each arm is timed separately and sampled for process-tree PSS about every two seconds. The replay also saves peak cgroup memory and failure logs. Validation checks the exit code, OOM status, input cell count, trees and inference tables from both rounds. Successful arms record output hashes that are rechecked on resume. Move a failed arm directory aside before resuming the queue.

[schedule.tsv](../paper/benchmarks/records/schedule.tsv) gives the order of all 22 arms, including the initial 18 and four additional TNBC1 arms. With `--scaling`, the six nested subset runs are executed between these two blocks in the original order. The three smaller subsets use prefixes of the frozen 10K barcode order and are checked against nine input hashes. The 10K endpoint uses the formal pairs.

## Summarize completed runs

```bash
pixi run python paper/benchmarks/replay/benchmark.py summarize \
  --archive inputs/official_numbat_152_v02_20261122 \
  --output results/benchmark_recomputed --scaling
```

This command checks each arm and its recorded outputs, then reconstructs the initial three-pair summaries, the full 22-arm table, the final medians and the integrity manifest. Scaling summaries use stage records from logs, trees and workload tables for both rounds. The earlier scaling archive records completion of both rounds in `endpoint.json`.

Rebuilding figure sources also uses the Melanoma component replays, SNU601 DNA comparison and tree comparison tables. The experiment archive root must contain `official_numbat_152_v02_20261122` and `melanoma_nextgem`.

```bash
pixi run Rscript --vanilla paper/figures/prepare.R \
  inputs/server_runs inputs/event_tree_review/source results/figure_source
```

Run `pixi run plot-paper` to redraw the submission figures from the checked-in source tables.
