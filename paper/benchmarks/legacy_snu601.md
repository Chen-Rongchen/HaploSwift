# Legacy three-arm SNU601 inference benchmark

This record covers the early G4-A comparison, with one run per arm. All three arms used the same SNU601 expression and phased allele counts, 16 cores and separate output directories. See the [paper figure sources](../figures/README.md) for the formal three-dataset benchmark and [FASTQ and BAM workflows](../../docs/fastq_workflow.md) for input preparation.

## Annotation data

If the standard engine's Pixi environment lacks `GenomeInfoDbData` because Conda post-install scripts were skipped, install the version from the lock file.

```bash
curl -fL -o GenomeInfoDbData_1.2.13.tar.gz \
  https://bioconductor.org/packages/3.20/data/annotation/src/contrib/GenomeInfoDbData_1.2.13.tar.gz
echo '8798e58b89d84d9fa6a85f2191704668  GenomeInfoDbData_1.2.13.tar.gz' | md5sum -c -
pixi run R CMD INSTALL GenomeInfoDbData_1.2.13.tar.gz
```

## Run and verify

Set `run` to the directory containing the historical inference inputs and barcodes. Each arm writes `arm_provenance.txt`, `time_v.txt` and process-tree PSS sampled every five seconds. When regenerating inputs, first check matrix dimensions, cell identifiers and variant keys.

```bash
run=results/snu601
benchmark=results/snu601-benchmark
for arm in A B C; do
  bash paper/benchmarks/g4a_run_arm.sh "$arm" "$run" "$benchmark" || exit
  pixi run python paper/benchmarks/g4a_verify_arm.py \
    "$arm" "$benchmark/g4a_$arm" || exit
done
pixi run Rscript paper/benchmarks/g4a_compare.R "$benchmark"
```

| Arm | HMM | Likelihood | Wall (s) | Peak PSS (GiB) |
| --- | --- | --- | ---: | ---: |
| A | Numbat reference | Original | 2,376 | 50.39 |
| B | C1 | Original | 2,272 | 50.86 |
| C | C1 | AGH40 | 1,872 | 43.09 |

The expression matrix contained 24,618 genes and 5,854 cells. The phased allele counts comprised 1,557,001 rows, 86,605 SNPs and 5,851 cells. All three arms agreed on the coordinates and states of 41 consensus intervals, malignant cell classifications and clone membership after label matching. Arm C saved 21.2% of wall time versus arm A (1.269× speedup). Its peak process-tree PSS during inference was 43.09 GiB.
