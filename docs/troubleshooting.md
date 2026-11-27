# Troubleshooting

| Symptom | Check |
| --- | --- |
| `pixi run` cannot find HaploSwift | Run it in the cloned HaploSwift repository. Run `pixi install` and `pixi run smoke`. |
| Optimized inference stops while loading scistreer or checking a native signature | Run the backend installer in [Installation](installation.md) in the same Pixi environment. Inspect `logs/infer/run.log`. |
| Pileup blocks with a BAM or reference error | Check the coordinate-sorted BAM, its index, `CB`/`UB` tags, and matching GRCh38 contig names and SNP alleles. |
| Expression and allele barcodes disagree | Use exact barcode strings from the matched sample, preserving suffixes. Confirm the expression RDS columns and the cell list. |
| The manifest shows `NOT_EVALUATED` cells | Check phased coverage and barcode matching. Use the reported evaluated-cell denominator for downstream summaries. |
| Inference already has outputs | Resume with the original configuration. Use `--force` to archive the previous inference and rerun or `--outdir` to choose a new output directory. |
| The workflow reports `NO_CNV` | Read `profile/inference_status.json` for the LLR or entropy reason. The workflow succeeded and stopped before packaging clone outputs. |

Check the [input contract](inputs.md) before rerunning a failed stage and the [output guide](outputs.md) before treating a package as complete.
