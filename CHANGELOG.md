# Changelog

## 0.1.0 (2026-11-18)

- Added the `run`, `infer` and `export` commands and a locked Linux
  environment with STAR, cellsnp-lite, Eagle2 and Numbat.
- Added checkpointed FASTQ processing and CNV inference with the C1 allele
  HMM and AGH40 Poisson-lognormal backend.
- Added a result manifest, per-cell CNV tables, clone outputs and plots.
- Added portable configuration examples and a three-arm SNU-601 benchmark.
- FASTQ support covers 10x Chromium 3′ v2. Existing BAM input is outside
  the supported command-line workflow.
