# Output files

A complete run writes the inference rounds to `numbat/` and publishes the final delivery to `package/`. The default inference settings run two rounds. Paths below are relative to the run output directory.

| File | Use |
| --- | --- |
| `package/cnv/segments.tsv.gz` | Coordinates and states of consensus CNV regions |
| `package/cnv/cell_segment_final.tsv.gz` | Final CNV state for each reported cell and physical interval |
| `package/cnv/clone_assignments.tsv.gz` | Malignancy call, its probability and clone identifier |
| `package/metadata/cell_metadata.tsv.gz` | Cell-level QC, malignancy and inference status |
| `package/cnv/cell_phylogeny.rds` | Final cell tree |
| `package/figures/` | CNV landscape, clone profiles and consensus segments in PDF and PNG |
| `package/run/manifest.json` | Completion status, input and output hashes, and figure provenance |
| `numbat/clone_post_1.tsv`, `numbat/clone_post_2.tsv` | Round-specific inference outputs |

`NOT_EVALUATED` marks a listed cell without the information needed for an exported per-cell call, for example where phased allele evidence is absent. Treat such a cell as missing when counting classifications. Clone IDs identify groups within a run. Compare cells assigned to each group when matching clones across runs.

Check `sample_status`, `n_evaluated_cells`, `n_not_evaluated`, `table_export_complete`, `plot_status` and `delivery_complete` in the manifest. For new inference runs, the `inference` object carries the engine, software version and `completed_round` recorded after successful inference. Export and figures use that round. The standalone engine records the installed core version. The historical optimized engine verifies Numbat 1.5.2 and records native signatures in `profile/fixed_functions.tsv` and `profile/fixed_binaries.tsv`. Historical exports may lack the `inference` object.

The manifest declares `delivery_mode`. The `data` mode applies to `--no-plots` runs and standalone `haploswift export`. It requires the exported tables and any requested inputs copied to the package. The `full` mode also requires the six PDF and PNG files and their plotting provenance. The figures stage registers these files and updates the delivery to `full`.

The verifier checks the required files and registered hashes for the declared mode. The manifest and its QC summary copy are metadata and are excluded from their own hash list.

```bash
pixi run python analysis/scripts/verify_package.py \
  --package results/ATC2_example/package \
  --numbat-dir results/ATC2_example/numbat
```

## Coordinates and CNV fields

| Field or file | Definition |
| --- | --- |
| `chrom`, `start`, `end` in `segments.tsv.gz` | GRCh38 coordinates, one-based and end-inclusive. An interval covers `end - start + 1` bases. |
| `cell_segment_states.tsv.gz` | Candidate states from the recorded final round, mapped to consensus segments for evaluated cells. The `segment_id` may include a state suffix after `\|`. `p_cnv` comes from the joint posterior table. |
| `cell_segment_final.tsv.gz` | One reported state per evaluated cell and physical interval. The exporter removes the state suffix, selects the candidate with the greatest `p_cnv` and keeps the first encountered candidate on an exact tie. Use the physical ID to match coordinates in the consensus table. |
| `cnv_state` | Numbat event type from the joint posterior record, such as `amp`, `bamp`, `del`, `bdel`, `loh` or `neu`. This field describes the reported event type. |
| `cnv_burden` | Per-cell fraction computed from the exported round's joint posterior records. The numerator is the sum across chromosomes of the union lengths of amplified or deleted intervals. The denominator is the sum across chromosomes of the union lengths of all evaluable intervals in those records. Coordinates are one-based and end-inclusive. Overlapping and multi-allelic intervals contribute each base once to each union. Copy-neutral LOH contributes only to the denominator. The field is blank for unevaluated cells or a missing denominator. |

Keep `NOT_EVALUATED` cells as missing in classification, burden and clone summaries. Report their count alongside the evaluated denominator.

## Samples with no retained CNV

When Numbat returns normally after LLR or entropy filtering removes the available events, HaploSwift writes `profile/inference_status.json` with `status: NO_CNV`, the filter in `reason` and the upstream message. The CLI exits successfully and skips export and figures. This is a sample-level outcome. Any completed intermediate round files remain in `numbat/`.

## Successful inference and benchmark checks

`profile/inference_status.json` records `SUCCESS` and `completed_round` after Numbat returns successfully and the inference result has been written. An interrupted run returns a failure and leaves no success record. Retrying inference archives any previous inference files and logs in a `previous-inference-*` directory.

In historical optimized runs, permitted PLN reference fallbacks are recorded in `profile/pln_fit_summary.tsv` and `pln_fallbacks` in the status. Experimental runs can opt into `HAPLOSWIFT_BENCHMARK=1` to require two rounds and enforce the optimized benchmark's handoff and zero-fallback checks.

`benchmark.tsv` provides diagnostics for the current run. The stage PSS columns use live process-tree samples in `logs/<stage>/profile/tree_pss.tsv`. Each sample counts a process by PID and start time.

## Reading cell-level copy-number calls

The first three columns of cell_segment_final.tsv.gz retain their original meanings. cnv_state describes the selected segment event. The following columns come from the same row of the final joint posterior.

| Field | Definition |
|---|---|
| seg | Original candidate identifier including any state suffix |
| cnv_state_map | Posterior maximum over neu, loh, del, amp, bamp and bdel |
| cnv_state_map_5 | Numbat 1.5.2 MAP rule, first maximum over neu, loh, del, amp and bamp |
| direction_map | Posterior maximum over relative_baseline (neu + loh), relative_loss (del + bdel) and relative_gain (amp + bamp) |

The exporter selects the greatest p_cnv per cell and physical interval, keeping the first candidate on exact ties. It retains only evaluated cells. Standalone joint_post_<round>.tsv files include cnv_state_map_5 in addition to the native six-state cnv_state_map used for heatmaps. The five-state rule leaves p_bdel out of the comparison. It never changes probabilities or tree inference. Numerical differences in posterior probabilities can still change close calls. The exporter can recover the five-state label from older tables when all five probability columns are present. Other unavailable fields remain empty. For comparisons with other tools, report whether the denominator is all candidate rows or retained physical intervals.
