# ATC2 quick start

ATC2 is a 173-cell example with detectable copy-number alterations. Run the following commands from the repository root on Linux x86-64 with [Pixi and the required system tools](installation.md).

```bash
pixi install
pixi run smoke
pixi run example-atc2
```

The complete task runs the following steps. Run an individual command to inspect a particular stage.

```bash
bash examples/ATC2/fetch.sh
pixi run bash analysis/scripts/install_optimized.sh
pixi run Rscript --vanilla examples/ATC2/prepare.R
pixi run haploswift run --config examples/ATC2/infer.yaml
pixi run verify-atc2
```

`fetch.sh` downloads Numbat's ATC2 expression matrix and phased allele counts and Eagle 2.4.1's hg38 genetic map from their original sources, then checks their SHA-256 hashes. The installer retrieves scistreer 1.2.0 and CCPhylo 0.9.2, builds the local optimized backend and records its numerical kernels. Inference checks the loaded functions and binary signatures at startup.

`prepare.R` creates two RDS files and a barcode list in `data/ATC2_example/`. It assigns genetic positions from the left endpoints of the hg38 map and leaves positions outside the map missing. The example uses seed 1, two threads and the `optimized` engine. To redraw completed results, run `figures.sh` and `verify.R`. Use an empty output directory for a fresh inference run.

| File relative to `results/ATC2_example/` | Contents |
| --- | --- |
| `package/cnv/segments.tsv.gz` | Consensus CNV intervals |
| `package/cnv/cell_segment_final.tsv.gz` | Final cell–interval states |
| `package/cnv/clone_assignments.tsv.gz` | Cell classifications and clone assignments |
| `package/cnv/cell_phylogeny.rds` | Delivered cell phylogeny |
| `numbat/treeML_2.rds` | Complete round 2 cell tree |
| `package/figures/` | Consensus intervals, clone profiles and CNV landscape in PDF and PNG |
| `package/run/manifest.json` | Run status and artifact checksums |

The example produced 31 consensus intervals and 3,979 final cell–interval states in a clean Pixi environment. Cell classifications and clone memberships matched the frozen reference in both rounds. `verify.R` checks clone partitions independently of label numbering, all 173 tree tips in both rounds, the loss at chr1:826206–248916897 and the figure checksums.

See the [ATC2 tutorial](quickstart.md) for the consensus plot, its interpretation and resource measurements.
