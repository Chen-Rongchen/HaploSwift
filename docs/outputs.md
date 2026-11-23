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
