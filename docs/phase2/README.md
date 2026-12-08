# Phase 2 development snapshot

The paper reproduction point is `v0.2.9` at `3f9d1fe`. The stable development comparator is `91d16b4` (core 0.3.2). The engineering candidate adds sparse initial clustering and incremental NNI. A second profile also indexes allele sites during final clone aggregation. Both profiles are research entry points on this branch. The stable CLI and core keep their original behavior.

## Running the engineering profiles

Install the locked Pixi environment and standalone core as described in the [core installation notes](../standalone_core.md). From the repository root, use the same eight positional arguments as `analysis/scripts/run_core.R`. The sixth argument is the RNG seed and the eighth is the worker schedule as a JSON string. The output directory must be writable.

```bash
export HAPLOSWIFT_ROOT="$PWD"
HS_RESEARCH_PROFILE=joint pixi run --locked Rscript --vanilla \
  analysis/research/phase2/engineering/run_candidate.R \
  "$counts_rds" "$alleles_rds" "$barcodes_txt" "$out_dir" \
  "$workers" "$seed" 0.3.2 "$stage_workers_json"
```

Use `HS_RESEARCH_PROFILE=indexed` with a separate output directory for the memory alternative. The indexed implementation assumes disjoint final clone memberships and integer-valued read counts within the accumulator range. Earlier rounds contain overlapping subtrees. The index hook applies only to the final call. The scripts load compiled research kernels into the inference process. Compilation and local cache state can affect startup time.

## Observed results and comparator definitions

15,314 cells, 16 threads, 24 GiB cgroup, swap disabled, two rounds, plotting skipped. Each row is one historical run on the same input and schedule. PSS below uses the inference-phase sampler. Wall time excludes export.

| Implementation | Inference minutes | Peak PSS (GiB) | cgroup peak (GiB) |
|---|---:|---:|---:|
| Stable 0.3.2 | 79.22 | 21.48 | 24.000 |
| NNI alone | 78.13 | 21.79 | 24.000 |
| Sparse clustering alone | 65.36 | 20.03 | 22.629 |
| Joint engineering candidate | 63.02 | 20.54 | 23.254 |
| Joint plus final site index | 76.23 | 18.83 | 22.726 |

For the last three-arm comparison (stable, joint, joint plus index), both rounds' ten core files and the decompressed final clone table match across arms. The index arm's final aggregation interval used 16.93 GiB sampled PSS versus 20.61 GiB for joint. Of the approximately 793 additional inference seconds, 758 preceded final aggregation between matched log boundaries. The historical stage-two core took 135.65 minutes. A direct speedup against the submission version requires a workload both versions complete. [Aggregate tables and hashes](benchmarks/)

## Accuracy research

| Implementation and evidence | Decision |
|---|---|
| Six-state readout and missing allele evidence | Incorporated in the stable core. State-label recovery and independent DNA accuracy use different denominators. |
| Multigene expression reference | CRC02 benefited, CRC01 regressed. Retain for research. |
| Candidate union, shared beta-binomial concentration, first dual segmentation and low-information dispersion fallback | Archived. Held-out RNA prediction, representation of additional states and narrower boundaries did not ensure better DNA dosage decisions. |
| Local candidate sharing, carrier neighbors and event-specific mixture | Local Loss recovery with substantial Baseline costs. Retain the discovery implementation and mixture comparator for research. |
| Two-track screening and Gain–LOH competition | CRC01 full feedback recovered 230 net Gain windows on chr20 and lost 280 on chr8. Final BA improved by 0.137 pp while overall Gain recall fell. Retain the native-emission joint model as a historical comparator. |
| Single neutral-expression exception | Final dosage directions unchanged across 152,628 CRC01 and CRC02 windows. Archived. |

[Selected algorithm and replay source](../../analysis/research/phase2/m6/) retains historical input contracts and intermediate filenames. Replaying those experiments requires the original server-side inputs. The benchmark directory contains aggregate results. Patient matrices, reads, per-cell posteriors and full inference outputs remain on the analysis server.

PTO037 is reserved for evaluation of the frozen core. M6 development continues on development patients. Read the [source review and implementation opportunities](source-review.md) for candidate work.
