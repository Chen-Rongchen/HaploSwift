# Installation

The supported platform is Linux x86-64. Install [Pixi](https://pixi.sh/) and make sure `bash`, `curl`, `tar`, `unzip`, `zstd`, `patch`, `sha256sum`, `flock`, `make` and a C++17 compiler are available. The project lock installs R 4.4.3, Numbat 1.5.2, Python, STAR, samtools, bcftools, cellsnp-lite and Eagle2. The second lock records the compiler used for PLN integral reuse.

From the repository root, run:

```bash
pixi install --locked
pixi run --locked smoke
```

For the recommended `optimized` engine on your own inputs, build the backend once in the installed environment.

```bash
pixi run --locked bash analysis/scripts/install_optimized.sh
```

The installer verifies the downloaded archives, builds patched scistreer and installs the compiled backend in the Pixi environment. Run the installer again after upgrading HaploSwift. Multiple optimized inference jobs can share the installed backend. Installation needs a writable environment and network access for dependencies. The ATC2 task also installs the backend as part of the tutorial. [ATC2 tutorial](quickstart.md) · [Troubleshooting](troubleshooting.md)
