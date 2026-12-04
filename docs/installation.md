# Installation

The supported platform is Linux x86-64. Install [Pixi](https://pixi.sh/) and make sure `bash`, `curl`, `tar`, `unzip`, `zstd`, `patch`, `sha256sum`, `flock`, `make` and a C++17 compiler are available. The project lock installs R 4.4.3, Python, STAR, samtools, bcftools, cellsnp-lite and Eagle2. A separate toolchain lock records the compiler used for PLN integral reuse.

From the repository root, run:

```bash
pixi install --locked
pixi run --locked install-core
pixi run --locked smoke
```

The installer checks the source archives and builds the standalone R package and native dependencies. Run it again after a software upgrade. Installation requires a writable environment and network access for missing dependencies. [ATC2 tutorial](quickstart.md) · [Troubleshooting](troubleshooting.md)

## Replaying older configurations

The public YAML interface defaults to `engine: standalone` starting in development version 0.2.19. To reproduce an older YAML configuration that omitted the engine, set `engine: standard` explicitly. Select `engine: optimized` for the historical fixed implementation. The CLI runs either historical backend in the separate Numbat 1.5.2 environment. Prepare it from the repository root with:

```bash
pixi run --locked --manifest-path analysis/legacy/pixi.toml install-legacy
```

For an exact replay of the published benchmark, use the recorded source revision and inputs. [Benchmark replay](benchmark_replay.md)
