# HaploSwift

HaploSwift turns paired single-cell RNA-seq FASTQs into copy-number profiles,
clone assignments and figures. It runs STARsolo, cellsnp-lite and Eagle2,
then uses an optimized Numbat inference engine.

## Install

On Linux x86-64 with [Pixi](https://pixi.sh/):

```bash
git clone https://github.com/Chen-Rongchen/HaploSwift.git
cd HaploSwift
pixi install --locked
```

If Pixi skips the Bioconductor post-link step, follow the
[annotation data setup](docs/reproducibility.md#install-annotation-data).

## Run

```bash
mkdir -p configs/local
cp configs/examples/snu601.yaml configs/local/sample.yaml
# Edit the input, reference and output paths in configs/local/sample.yaml.
pixi run --locked haploswift run --config configs/local/sample.yaml
```

The FASTQ workflow supports 10x Chromium 3′ v2. Run from the repository root.
See [reference setup and the SNU-601 benchmark](docs/reproducibility.md) for
the reference files and an example you can reproduce.

If you already have a count matrix and phased Numbat allele counts, use
`infer` with [the RDS example](configs/examples/infer.yaml). Use
`pixi run --locked haploswift --help` to see the commands.

## Results

After a positive FASTQ run, find the tables, figures and checksum manifest
under `package/` in the configured output directory. Use
`cnv/cell_segment_final.tsv.gz` for per-cell hard calls. Cells without phased
allele records are marked `NOT_EVALUATED`.

可选的逐细胞 PLN 拟合加速配置与回退行为见[版本记录](docs/CHANGELOG.md)。

See the [v0.1.1 release notes](CHANGELOG.md) for the FASTQ export fix and its validation.

[Changelog](CHANGELOG.md) · [Citation](CITATION.cff) · [License](LICENSE)
