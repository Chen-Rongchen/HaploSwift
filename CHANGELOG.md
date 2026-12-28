# Changelog

## 0.3.5 (2026-12-28)

- Add cnv_state_map_5 to standalone joint posteriors and the final interval export. This field follows the Numbat 1.5.2 five-state MAP rule. The native six-state label, dosage calls and heatmap are unchanged.

- Expose the optional STAR sorting budget in FASTQ YAML and add a desktop example.
- Preserve selected segment IDs and the posterior readouts in the final interval table.
- Check the loaded scistreer NNI implementation before tree refinement.
- Clarify the licensing of the branch-length patch and the installed dependency.

## 0.3.4 (2026-12-28)

- Simplify the source distribution and documentation around installation, input formats, resource settings and the ATC2 example.
- Retain the inference algorithms, default parameters and resource profiles from v0.3.3.

## 0.3.3 (2026-12-28)

- Use hahmmr 1.0.0 likelihood scoring in the standalone core. Keep fitted baseline reuse, the fused gradient and bounded dose optimization.
- Evaluate second-round single-cell expression posteriors in a separate R session. Keep the same worker limits, chromosome factors and random number stream. The parent waits for the result and removes temporary transfer files.
- Provide [desktop](configs/examples/resources_28GiB.yaml) and [workstation](configs/examples/resources_64GiB.yaml) resource examples. Set the memory limit and swap policy in the scheduler.

## 0.3.2 (2026-12-07)

- Include balanced deletion (`bdel`) in fine-state calls and heatmaps. Report relative total dosage by marginalizing genotype probabilities. Skip missing allelic observations before likelihood aggregation.
- Reuse adaptive integration results for the PLN baseline objective and gradient. Fit continuous segment doses by bounded Brent optimization with explicit endpoint checks. Compute clone posteriors in blocks of cells.

## 0.3.1 (unreleased, 2026-12-04)

- Set standalone inference worker limits by round and stage in the R API or YAML configuration. Changing these limits invalidates the inference checkpoint. The CLI filters prepared inputs before entering the core so it can release unused input objects.

## 0.3.0 (2026-12-04)

**Independent inference core and unified production workflow**

- `haploswiftCore::run_haploswift()` is the public R entry point. The CLI uses the same independent core for FASTQ, BAM plus counts, and prepared inputs. On Linux x86-64, install it with `pixi run --locked install-core`.
- Existing YAML files that omit `engine` now use the standalone core. Select `engine: standard` or `engine: optimized` to replay an older configuration in the isolated Numbat 1.5.2 environment.
- The FASTQ adapter covers eight 10x chemistry and transcript-read configurations. Real-library validation ranges from phased allele counts to completed inference. The scope for each configuration is listed in [the workflow guide](https://github.com/Chen-Rongchen/HaploSwift/blob/v0.3.0/docs/fastq_workflow.md).
- The core uses packed binary distances for seed-tree construction, supports separate expression and HMM worker counts, and stops before checkpointing when a grouped HMM result is incomplete.

## Earlier versions

Versions before 0.3.0 used the Numbat R package for inference. See the [installation guide](docs/installation.md) to run older configurations.
