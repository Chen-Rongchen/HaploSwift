# Output files

A complete run writes the two inference rounds to `numbat/` and publishes the final delivery to `package/`. Paths below are relative to the run output directory.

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

Check `sample_status`, `n_evaluated_cells`, `n_not_evaluated`, `table_export_complete`, `plot_status` and `delivery_complete` in the manifest. For new inference runs, the `inference` object carries the engine, internal implementation and HaploSwift version recorded by the inference checkpoint. The optimized engine verifies Numbat 1.5.2; native signatures are in `profile/fixed_functions.tsv` and `profile/fixed_binaries.tsv`. Historical exports may lack the `inference` object.

For a complete delivery, the verifier checks required files, registered hashes and plotting provenance.

```bash
pixi run python analysis/scripts/verify_package.py \
  --package results/ATC2_example/package \
  --numbat-dir results/ATC2_example/numbat
```

## Coordinates and CNV fields

| Field or file | Definition |
| --- | --- |
| `chrom`, `start`, `end` in `segments.tsv.gz` | GRCh38 coordinates, one-based and end-inclusive. An interval covers `end - start + 1` bases. |
| `cell_segment_states.tsv.gz` | Round-two candidate states mapped to consensus segments for evaluated cells. The `segment_id` may include a state suffix after `\|`. `p_cnv` comes from the joint posterior table. |
| `cell_segment_final.tsv.gz` | One reported state per evaluated cell and physical interval. The exporter removes the state suffix, selects the candidate with the greatest `p_cnv` and keeps the first encountered candidate on an exact tie. Use the physical ID to match coordinates in the consensus table. |
| `cnv_state` | Numbat event type from the joint posterior record, such as `amp`, `bamp`, `del`, `bdel`, `loh` or `neu`. This field describes the reported event type. |
| `cnv_burden` | Per-cell fraction. The numerator is the union length in bases of amplified or deleted intervals, grouped by chromosome. The denominator is the sum of interval lengths after keeping the first round-two joint posterior row for each cell, chromosome and upstream segment key. Copy-neutral LOH contributes only to the denominator. The field is blank for unevaluated cells or a missing denominator. |

Keep `NOT_EVALUATED` cells as missing in classification, burden and clone summaries. Report their count alongside the evaluated denominator.

## Samples with no retained CNV

When Numbat returns normally after LLR or entropy filtering removes the available events, HaploSwift writes `profile/inference_status.json` with `status: NO_CNV`, the filter in `reason` and the upstream message. The CLI exits successfully and skips export and figures. This is a sample-level outcome. Any completed intermediate round files remain in `numbat/`.
