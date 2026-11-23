# Changelog

0.2.1 开发候选的改动与适用范围见 [docs/CHANGELOG.md](docs/CHANGELOG.md)。

## 0.1.1 (2026-11-19)

- FASTQ runs now export the phased allele RDS and mark cells without phased
  evidence as `NOT_EVALUATED`. The export checkpoint tracks both resolved RDS
  paths so resuming an older run rebuilds its delivery package.
- Documented how to install the locked Bioconductor annotation data when
  Pixi skips the post-link step.

SNU-601 validation completed the compute stages from raw FASTQ with v0.1.0.
Resuming that run with v0.1.1 rebuilt and verified the delivery package from
the same inference outputs. The corrected package contains 5,851 evaluated
cells and 3 cells marked `NOT_EVALUATED`. The full-run timing applies to
the v0.1.0 invocation.

## 0.1.0 (2026-11-18)

- Added the `run`, `infer` and `export` commands and a locked Linux
  environment with STAR, cellsnp-lite, Eagle2 and Numbat.
- Added checkpointed FASTQ processing and CNV inference with the C1 allele
  HMM and AGH40 Poisson-lognormal backend.
- Added a result manifest, per-cell CNV tables, clone outputs and plots.
- Added portable configuration examples and a three-arm SNU-601 benchmark.
- FASTQ support covers 10x Chromium 3′ v2. Existing BAM input is outside
  the supported command-line workflow.
