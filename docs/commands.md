# Commands

| Entry point | What it does |
| --- | --- |
| `pixi run haploswift run --config sample.yaml` | Runs all applicable stages from the selected input mode through export and plotting |
| `pixi run haploswift infer --config prepared.yaml` | Runs the inference stage on prepared RDS inputs |
| `pixi run haploswift export --help` | Lists inputs for packaging an existing result |

```bash
pixi run haploswift run --config configs/examples/snu601.yaml
pixi run haploswift run --config configs/examples/bam.yaml
pixi run haploswift infer --config configs/examples/infer.yaml
```

The public YAML interface uses the standalone core by default. Older configurations can select their recorded backend explicitly. [Installation and migration](installation.md#replaying-older-configurations)

Resume the same sample with the same configuration and output directory. Completed stages with matching checkpoints are reused. For changed inputs or a fresh inference, choose a new directory with `--outdir`. Check a stage plan with `--dry-run`. A run that stops at `NO_CNV` has no positive clone result to package.

To export and plot a completed direct inference, run the same prepared-input configuration with `run`. To redraw the ATC2 figures alone, run `pixi run bash examples/ATC2/figures.sh`. To redraw paper figures, see [Paper figure sources](../paper/figures/README.md).
