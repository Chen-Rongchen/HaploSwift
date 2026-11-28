# Formal benchmark reproduction record

[Results and measurement definitions](../../docs/benchmark.md) · [Paper figures](../figures/README.md) · [Release validation](../provenance/submission_audit.md) · [Replay instructions](../../docs/benchmark_replay.md)

## Inputs and versions

The performance comparison uses nine frozen files, one count RDS, allele RDS and cell list per dataset. [Input manifest](records/inputs.tsv) records their sizes and SHA-256 hashes. Paths are relative to the frozen input directory.

| Workload | Data origin | Analyzed cells |
| --- | --- | ---: |
| TNBC1 | [Numbat example data](https://github.com/kharchenkolab/numbat/tree/stable/data) and the [source sequencing accession](https://www.ebi.ac.uk/ena/browser/view/SRR11546787) | 1,097 |
| SNU601 | [ENA SRR10805153](https://www.ebi.ac.uk/ena/browser/view/SRR10805153), prepared with the documented STARsolo workflow | 5,854 |
| Melanoma 10K | [10x Genomics DTC Melanoma, Next GEM Single Cell 3′ v3.1](https://www.10xgenomics.com/datasets/10k-human-dtc-melanoma-NextGEM), fixed set of eligible barcodes | 10,000 |

The processed freeze includes specific conversions and selected barcodes. The upstream links identify the source studies. Match the input hashes before treating a re-created input as the exact benchmark file. The [Zenodo benchmark record](https://doi.org/10.5281/zenodo.24619448) provides the frozen inputs, official Numbat environment, benchmark evidence and SHA-256 checksums. The figure sources, executed schedule, input manifest and measured per-arm records are included here. The SNU601 DNA comparison uses [the published group-level scWGS reference](https://doi.org/10.5281/zenodo.20260649).

The official comparison arm used the CRAN Numbat 1.5.2 source in an isolated R 4.4.3 environment. The optimized arm used HaploSwift commit `036d995d3f15606b04eaa3ceda416c9795c4a6a7`. A [Git snapshot](https://github.com/Chen-Rongchen/HaploSwift/tree/2dc78fa01711c77d7bea885f43ad5bb06ce90980) has the same tree. Verify its bytes with the [file SHA-256 manifest](replay/SOURCE_FILES_SHA256SUMS). The release CLI exposes the equivalent fixed implementation as `engine: optimized` and records the installed package identity and runtime signatures. [Official Numbat distribution](https://cran.r-project.org/package=numbat)

## Run order and measurements

[Executed schedule](records/schedule.tsv) records 22 sequential runs, with the official and optimized arms adjacent in each pair. The same CPU allocation, 16 threads, hg38, seed 1, Numbat's `ref_hca` and `t = 1e-5` were used. Each arm had an independent cgroup. The per-arm wall time includes complete inference through writing the expected inference files. `core_wall_sec` separately records the inference call. The sampler took process-tree PSS readings at approximately two-second intervals. Use `peak_pss_kib / 2^20` for GiB and `cgroup_peak_bytes / 10^9` for GB. Upstream preparation, final packaging and plotting are reported separately.

TNBC1 expanded from three to five pairs after an arm crossed the prespecified 5% wall-time CV threshold. The original three pairs remain in the records. The [scaling schedule](records/scaling_schedule.tsv) records the six added Melanoma subset runs. The 10K endpoint reuses the three formal pairs.

## Verify and redraw

```bash
(cd paper/benchmarks/records && sha256sum --check SHA256SUMS)
pixi run plot-paper
```

[Accepted per-arm metrics](records/summary.tsv), [median result table](records/final_results.tsv), [nested scale effects](records/paired_scaling.tsv) and the [figure TSVs](../figures/source) are provided. The figure preparation script [prepare.R](../figures/prepare.R) derives plot tables from the experiment archives and requires the accepted 22 arms and both rounds at every planned scale before replacing the figure tables. The draw script [draw.R](../figures/draw.R) uses the bundled tables to regenerate the paper panels. Re-running the full experiment and regenerating the tidy tables from all original artifacts require the frozen files and the server archive.

The [legacy SNU601 comparison](legacy_snu601.md) records a separate early experiment.
