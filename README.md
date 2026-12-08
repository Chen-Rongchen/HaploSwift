# HaploSwift

[Changelog](CHANGELOG.md) · [License](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)

[Phase 2 research snapshot, engineering profiles and source review](docs/phase2/README.md)

HaploSwift provides an independent inference core and a unified workflow for haplotype-aware copy-number analysis of single-cell RNA-seq. Its statistical model is derived from Numbat. It delivers CNV profiles, cell classifications, clone assignments and cell trees. In the frozen v0.2.9 paper benchmark on three datasets, HaploSwift reduced inference wall time and peak process-tree memory. [Benchmark results and scope](docs/benchmark.md)

HaploSwift runs on Linux x86-64. Start with expression and phased allele counts, a coordinate-sorted indexed BAM with matching expression counts, or 10x Gene Expression FASTQs. [Chemistries, transcript-read modes and validation scope](docs/fastq_workflow.md#start-from-fastq)

## Quick start

Install [Pixi and the system tools](docs/installation.md), then run the 173-cell ATC2 example.

```bash
git clone https://github.com/Chen-Rongchen/HaploSwift.git
cd HaploSwift
pixi install
pixi run smoke
pixi run example-atc2
```

The example downloads the inputs, installs the standalone core, completes two inference rounds, renders the figures and checks the scientific outputs. Results are written to `results/ATC2_example/`. [ATC2 tutorial with an example result](docs/quickstart.md)

The independent R core accepts prepared counts and phased alleles. The CLI uses this core by default for prepared inputs, BAMs and FASTQs. [Standalone installation and usage](docs/standalone_core.md)

## Run your own sample

| Starting point | Command | Configuration |
| --- | --- | --- |
| Expression RDS, phased allele RDS and cell barcodes | `haploswift infer` | [Prepared inputs](configs/examples/infer.yaml) |
| Indexed BAM, expression RDS and matching barcodes | `haploswift run` | [BAM input](configs/examples/bam.yaml) |
| 10x Gene Expression R1 and R2 FASTQs | `haploswift run` | [FASTQ input](configs/examples/snu601.yaml) |

Use `pixi run haploswift` to invoke the CLI. [Installation](docs/installation.md) · [Input formats](docs/inputs.md) · [Commands](docs/commands.md) · [Output files](docs/outputs.md) · [Troubleshooting](docs/troubleshooting.md)

## Reproduce results

- `pixi run test` checks public configurations and Python unit tests.
- `pixi run test-native` checks the numerical kernels, inference termination and Eagle2 workflow.
- `pixi run plot-paper` redraws the paper figures from the checked-in source tables. [Figure sources](paper/figures/README.md)
- The [benchmark record](paper/benchmarks/README.md) lists the frozen engine, input hashes, schedules and measurement tables.
- [Release verification](.github/workflows/verify.yml) checks the locked environments and the ATC2 results.

## Citation

Cite HaploSwift and Numbat using [CITATION.cff](CITATION.cff).
