# ATC2 tutorial

ATC2 is a 173-cell, CNV-positive example shipped by Numbat. HaploSwift uses the published expression and phased allele counts and prepares the inputs using the hg38 genetic map. [Installation and system tools](installation.md) · [Step-by-step ATC2 commands](atc2_quick_start.md)

```bash
pixi install
pixi run smoke
pixi run example-atc2
```

The task verifies input downloads, installs the optimized backend, runs two inference rounds with two threads and seed 1, generates the package, and checks the scientific results. The final check reports 173 cells, two rounds of classification and clone partitions, the expected chr1 loss, and six registered figures.

![ATC2 consensus CNV segments across chromosomes](images/atc2-consensus-segments.png)

In the consensus plot, dark blue marks inferred loss and gray marks neutral intervals. The chromosome 1 loss spans approximately 0.83–248.92 Mb in this run. In the separate clone profiles, colors distinguish inferred groups within the sample. Clone labels are local to a run.

Look in `results/ATC2_example/package/` for:

| File | What it shows |
| --- | --- |
| `figures/consensus_segments.png` | The 31 consensus intervals shown above |
| `cnv/cell_segment_final.tsv.gz` | 3,979 final cell–interval calls in this run |
| `cnv/clone_assignments.tsv.gz` | Cell classifications and clone assignments |
| `cnv/cell_phylogeny.rds` | Cell tree for the final round |
| `run/manifest.json` | Engine, software version, run status and file hashes |

The example uses about 246 MB of source archives when the annotation download is needed, in addition to Pixi packages. On the Linux validation host, creating a fresh Pixi environment from the existing package cache took 1.2 seconds. With the source archives already downloaded, the complete example took 7 minutes 47 seconds, including the backend build and output checks. The two-thread inference accounted for 6 minutes 14 seconds and reached 4.19 GiB in sampled process-tree PSS. First-time download speed depends on the network.

Use `pixi run verify-atc2` to check an existing result. To move on to your own sample, see [Input formats](inputs.md) and [Commands](commands.md).
