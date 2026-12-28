# Changelog

## 0.3.3 (2026-12-28)

- Use hahmmr 1.0.0 likelihood scoring in the standalone core. Keep fitted baseline reuse, the fused gradient and bounded dose optimization.
- Evaluate second-round single-cell expression posteriors in a separate R session. Keep the same worker limits, chromosome factors and random number stream. The parent waits for the result and removes temporary transfer files.
- Provide [desktop](configs/examples/resources_28GiB.yaml) and [workstation](configs/examples/resources_64GiB.yaml) resource examples. Set the memory limit and swap policy in the scheduler.

## 0.3.2 (2026-12-07)

- Include balanced deletion (`bdel`) in fine-state calls and heatmaps. Report relative total dosage by marginalizing genotype probabilities. Skip missing allelic observations before likelihood aggregation.
- Reuse adaptive integration results for the PLN baseline objective and gradient. Fit continuous segment doses by bounded Brent optimization with explicit endpoint checks. Compute clone posteriors in blocks of cells.
- The combined core completed two rounds on 15,314 melanoma cells in 79.22 minutes under a 24 GiB cgroup limit with zero swap and no OOM. Inference peak PSS was 21.48 GiB. Earlier single runs on this workload took 95.74 minutes with the fused gradient and 135.65 minutes with the phase-two baseline. Relative dosage calls and clone assignments matched the fused-gradient run in both rounds.
- This release also includes the per-round worker controls recorded below.

## 0.3.1 (unreleased, 2026-12-04)

- Set standalone inference worker limits by round and stage in the R API or YAML configuration. Changing these limits invalidates the inference checkpoint. The CLI filters prepared inputs before entering the core so it can release unused input objects.

## 0.3.0 (2026-12-04)

**Independent inference core and unified production workflow**

- `haploswiftCore::run_haploswift()` is the public R entry point. The CLI uses the same independent core for FASTQ, BAM plus counts, and prepared inputs. On Linux x86-64, install it with `pixi run --locked install-core`.
- Existing YAML files that omit `engine` now use the standalone core. Select `engine: standard` or `engine: optimized` to replay an older configuration in the isolated Numbat 1.5.2 environment.
- The FASTQ adapter covers eight 10x chemistry and transcript-read configurations. Real-library validation ranges from phased allele counts to completed inference. The scope for each configuration is listed in [the workflow guide](https://github.com/Chen-Rongchen/HaploSwift/blob/v0.3.0/docs/fastq_workflow.md).
- The core uses packed binary distances for seed-tree construction, supports separate expression and HMM worker counts, and stops before checkpointing when a grouped HMM result is incomplete.
- End-to-end validation on the release lineage used the complete SNU601 FASTQ pair (SRR10805153) at commit `10aa26b`. All ten stages completed, including two positive inference rounds. The run evaluated 5,851 of 5,854 filtered cells and reported 41 consensus intervals.
- The [v0.2.9 paper release](https://github.com/Chen-Rongchen/HaploSwift/releases/tag/v0.2.9) and [frozen benchmark source](https://github.com/Chen-Rongchen/HaploSwift/tree/2dc78fa01711c77d7bea885f43ad5bb06ce90980) remain the references for the published performance measurements.

## 0.2.19 (unreleased, 2026-12-04)

- Use the standalone core for public YAML configurations by default. Install it with `pixi run --locked install-core` from the repository root.
- Run explicitly selected `standard` and `optimized` engines in the separate legacy Pixi environment with the previous dependency lock. Historical pipeline JSON files retain their backend selection.

## 0.2.18 (unreleased, 2026-12-04)

- Add `engine: standalone` for FASTQ, BAM and prepared inputs. SNP preparation and inference use the independent core. The CLI records the installed core version and uses the same environment for export and plots.

## 0.2.17 (unreleased, 2026-12-04)

- Expose `haploswiftCore::run_haploswift()` as the standalone R entry point in core 0.0.5. Existing replay scripts may continue to call the same function through its `run_numbat()` alias.

## 0.2.16 (unreleased, 2026-12-04)

- Add explicit STARsolo layouts for singleplex GEM-X 3′ v4 and for 5′ v2 and GEM-X 5′ v3 Gene Expression in R2-only and paired-cDNA modes. Resume detects changes in transcript strand or mate clipping. See the [FASTQ workflow](docs/fastq_workflow.md) for validation scope.

## 0.2.15 (unreleased, 2026-12-03)

- Stop standalone and CLI inference when a grouped HMM or common-diploid worker fails to return its group and marker records. Inference checkpoints from earlier builds are recomputed on reuse.

## 0.2.14 (unreleased, 2026-12-03)

- Add separate expression-posterior and group HMM worker settings to the standalone R core. Both default to the global worker count.
- Verify standalone installation, the packed distance interface and the two-round ATC2 regression independently of the CLI environment in CI.

## 0.2.13 (unreleased, 2026-12-03)

- Use a packed double-precision distance file for the standalone inference core. The installer builds the reader with the pinned CCPhylo 0.9.2 source and retains the upstream DNJ implementation.

## 0.2.12 (unreleased, 2026-12-03)

- Add an independently installable R package for inference from prepared counts and phased alleles. Its Pixi environment pins R 4.4.3 and the development toolchain for the PLN fit. [Build and run the standalone core](docs/standalone_core.md).

## 0.2.11 (unreleased, 2026-12-03)

- Accept the GRCh38 Eagle panel's length-free chromosome declarations. Pileup still requires matching BAM and SNP VCF lengths and matching sampled positions and alleles on every autosome.

## 0.2.10 (unreleased, 2026-12-02)

- Configure STARsolo for paired Chromium 3′ v3 and v3.1 FASTQs with a 12-base UMI and a user-supplied chemistry-specific whitelist.

## 0.2.9 (2026-11-28)

- Use English for public documentation and user-facing messages.
- List dependency and component licenses in THIRD_PARTY_NOTICES.md.
- Compute CNV burden from physical interval unions by cell and chromosome. Write the cell-segment state table once.
- Verify data-only and full deliveries. Exclude self-referential manifest hashes and preserve artifact provenance.
- Deliver inference outputs according to the recorded status and completed round. Log supported numerical fallbacks while retaining the strict benchmark contract in benchmark mode.
- Check allele-likelihood and PLN depth boundaries. Quote upstream paths and propagate pileup and Eagle2 failures.
- Pin R 4.4.3 and Numbat 1.5.2. Seal optimized binaries and sample process-tree PSS by process identity.
- Add regression tests and reproducible r70 figure rendering to CI. The formal benchmark retains the original run commit `036d995` and equivalent archived source `2dc78fa`.

## 0.2.8 release candidate (2026-11-23)

- Record `NO_CNV` after likelihood-ratio or entropy filtering. This status skips full two-round validation, export and plotting and allows resume. Process errors report failure.
- Require consistent GRCh38/hg38 references for FASTQ, BAM and phased inputs.
- Provide a frozen source snapshot, formal schedule and summary commands. Figure preparation checks 22 arms and two rounds at each of four scales before replacing the source tables. Document output fields and clarify Melanoma labels.
- Verify run-status columns explicitly. Replaying the first three pairs retains the original nine columns and extension rule.

## 0.2.7 release candidate (2026-11-23)

- Add an indexed BAM input to `run` with counts RDS and barcodes. It performs allele counting, phasing, inference and delivery.
- Select `optimized` in the examples. It uses the internal fixed backend `fixed_v02`. Configurations without an engine use `standard`.
- Separate optimized backend installation from ATC2 downloads, fix the inference example YAML, organize paper and benchmark resources, and document the scistreer patch license.
- Record the engine and software version in checkpoints and delivery manifests. Add documentation navigation, the ATC2 tutorial, all five TNBC1 formal pairs and release validation.

## 0.2.6 release candidate (2026-11-23)

- Use standard Pixi commands for setup, examples, tests, plotting and the compiler toolchain. Include both lock files. The formal benchmark uses frozen engine `036d995`.

## 0.2.5 release candidate (2026-11-23)

- Add Pixi setup checks, unit and native regression tests, the CNV-positive ATC2 example and the figure-rendering task. Simplify the README quick start. The formal benchmark uses `036d995` and its original locks.

## 0.2.4 release candidate (2026-11-22)

- Verify the four added arms, summary signatures and pair IDs before including the extra TNBC1 runs in Fig. 2. The benchmark uses frozen engine `036d995`.

## 0.2.3 release candidate (2026-11-22)

- Render Fig. 3 after verifying both rounds for every planned scale. Packaging verifies rendered PDFs and scaling input hashes.
- Support the five-pair TNBC1 summary under the extension protocol. Show the posterior segment denominator in Fig. 4a and improve clone label spacing in Fig. S2.

## 0.2.2 release candidate (2026-11-22)

- Provide the public ATC2 example, reproducible input preparation, figure registration and scientific checks for both rounds.
- Include scripts and TSV source data to redraw the paper figures in the locked environment.

## 0.2.1 development candidate (2026-11-22)

- Add the fixed inference configuration for the formal comparison. Install branch-length-patched scistreer 1.2.0 separately and verify loaded functions at Numbat startup. Use the validated sparse representation, short-lived distance export process and dynamic neighbor joining. Record the loaded kernels and both round exports.

The fixed candidate passed installation in a separate Pixi workspace. Run `pixi run bash analysis/patches/fixed_v02/install.sh PATH/scistreer_1.2.0.tar.gz PATH/ccphylo` with the locked scistreer archive and validated CCPhylo executable. The installer builds and records local native libraries. The historical public inference configuration selects `engine: fixed_v02` and uses a new output directory. Inference verifies imported functions and binaries, records distance export, and reports failure on fallback or incomplete two-round delivery.

## 0.2.0 development version (2026-11-21)

- Add top-level `pln_fit: reuse` to the public `run` and `infer` configurations. The default `reference` uses the original cell fit. The HMM and fixed-state quadrature options are selected separately.
- Key each cell fit by observed count and the binary representation of the reference value. At each objective evaluation, integrate once per key at the current μ and σ using the original univariate Rdqags routine from hahmmr 1.0.0. Sum in gene order. The optimizer, starting values and bounds use the original implementation. Cell depth and reference values are scoped to the fit.
- Route all-zero, missing and nonfinite inputs to the original fit. Reject a short reference vector to prevent native out-of-bounds reads. Log reuse-kernel errors and retry with the original fit, propagating original errors. A requested reuse kernel that cannot compile causes startup to fail. Users can explicitly select `reference`. Preserve the original meaning of convergence code 52.
- Record the backend selection in input QC and inference timings. Changing it invalidates inference and downstream checkpoints. Historical original-fit runs can resume with the original signature.
- Record per-worker fit routes and `pln_fit_summary.tsv`. Count completed integrals at their call sites. The reuse fraction is the number avoided divided by the number originally needed. Fallback attempts are counted separately. Integrals inside upstream or partial failed calls are recorded as unknown.
- Use the univariate integral from [hahmmr 1.0.0](https://github.com/kharchenkolab/hahmmr) `poilog.cpp`, Copyright 2023 hahmmr authors, under the MIT license. Release working arrays before propagating an integration error.
- Build the optional kernel with GCC/G++ 13.4.0 in a separate locked Pixi environment. Other kernels use the main environment. GCC 16.2.0 lost bitwise agreement in μ and σ for frozen SNU601 fit 22. All 64 fits passed with the validated compiler.

## 0.1.1 (2026-11-19)

- Export phased allele counts as RDS after FASTQ processing. Mark cells without phased evidence as `NOT_EVALUATED`. Record both resolved RDS paths in the export checkpoint.
- Document installation of Bioconductor annotation data when Pixi skips Conda post-install scripts.

SNU601 ran from FASTQ with 0.1.0 and resumed for delivery validation with 0.1.1. It delivered 5,851 evaluated cells and three marked `NOT_EVALUATED`. The complete-run timing uses 0.1.0.

## 0.1.0 (2026-11-18)

- Add `run`, `infer` and `export` and a locked Linux environment with STAR, cellsnp-lite, Eagle2 and Numbat.
- Support 10x Chromium 3′ v2 FASTQs with checkpoints, the C1 allelic HMM and AGH40 Poisson–lognormal quadrature.
- Provide result manifests, cell-level CNV, clone figures, portable examples and a three-arm SNU601 benchmark. Support FASTQ and prepared inference inputs.
