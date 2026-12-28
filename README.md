# HaploSwift

[Changelog](CHANGELOG.md) | [License](LICENSE) | [Third-party notices](THIRD_PARTY_NOTICES.md)

HaploSwift provides an independent inference core and a unified workflow for haplotype-aware copy-number analysis of single-cell RNA-seq. Its statistical model is derived from Numbat. It delivers CNV profiles, cell classifications, clone assignments and cell trees.

HaploSwift runs on Linux x86-64. Start with expression and phased allele counts, a coordinate-sorted indexed BAM with matching expression counts, or 10x Gene Expression FASTQs. [Chemistries, transcript-read modes and validation scope](docs/fastq_workflow.md#start-from-fastq)

## Quick start

Install [Pixi and the system tools](docs/installation.md), then run the 173-cell ATC2 example.

```bash
git clone https://github.com/Chen-Rongchen/HaploSwift.git
cd HaploSwift
pixi install --locked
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

Use `pixi run haploswift` to invoke the CLI. [Installation](docs/installation.md) | [Input formats](docs/inputs.md) | [Commands](docs/commands.md) | [Output files](docs/outputs.md) | [Troubleshooting](docs/troubleshooting.md)

## Resource profiles for v0.3.3

The standalone core starts a fresh R session for second-round expression scoring. Workers receive the inputs needed for that stage without inheriting the first round's R heap.

| Inference profile | Hardware allocation | Worker settings |
| --- | --- | --- |
| [Workstation](configs/examples/resources_64GiB.yaml) | 8 cores, 16 threads, 64 GiB | Up to 16 workers per stage for all input sizes, including 15,314 cells |
| [Desktop](configs/examples/resources_28GiB.yaml) | 4 cores, 8 threads, 28 GiB | Up to 8 workers, with lower limits for group inference and second-round expression scoring |

Replace the example input paths and set a separate output directory for each run. Set CPU affinity, the memory cap and zero swap in the job scheduler. The YAML profiles control application workers only.

For workflows starting from FASTQ, STAR controls BAM sorting separately. In the SNU668 run we set the compiled pipeline JSON field `bamsort_ram` to `8589934592` bytes (8 GiB), which passes `--limitBAMsortRAM 8589934592` to STAR. This budget covers sorting only. The inference YAML examples start from prepared inputs.

## Verification and historical benchmarks

- `pixi run test` checks public configurations and Python unit tests.
- `pixi run test-native` checks the numerical kernels, inference termination and Eagle2 workflow.
- `pixi run plot-paper` redraws the historical figures from the checked-in source tables. [Figure sources](paper/figures/README.md)
- The [historical v0.2.9 benchmark record](paper/benchmarks/README.md) lists the frozen engine, input hashes, schedules and measurement tables.
- [Release verification](.github/workflows/verify.yml) checks the locked environments and the ATC2 results.

## Citation

Cite HaploSwift and Numbat using [CITATION.cff](CITATION.cff).
