# Installation

The validated platform is Linux x86-64. Install [Pixi](https://pixi.sh/) and make sure `bash`, `curl`, `tar`, `unzip`, `patch` and `sha256sum` are available on your system. Pixi installs the R and Python environment, including STAR, samtools, bcftools, cellsnp-lite and Eagle2. The two `pixi.lock` files record the main environment and the separate compiler used for PLN integral reuse.

From the repository root, run:

```bash
pixi install
pixi run smoke
```

For the recommended `optimized` engine on your own inputs, build the backend once in the installed environment.

```bash
pixi run bash analysis/scripts/install_optimized.sh
```

The installer verifies the downloaded archives, builds patched scistreer and registers the native backend. The ATC2 task performs this installation as part of the tutorial. First-time setup needs network access for dependencies and example resources. [ATC2 tutorial](quickstart.md) · [Troubleshooting](troubleshooting.md)
