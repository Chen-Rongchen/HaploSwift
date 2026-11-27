# Paper figures

The frozen r70 sources reproduce Figures 1–4 and S1–S4. Each figure is 180 mm wide and is generated as an SVG, a single-page PDF and a 600 dpi PNG. The drawings use Arial, including Arial Bold for panel letters.

From the repository root, install the locked environment and render:

```sh
pixi install --locked
pixi run --locked plot-paper
pixi run --locked python paper/figures/verify_render.py
```

Linux also needs Fontconfig, licensed Arial and Arial Bold fonts, and Poppler's `pdftoppm` and `pdftotext`. Confirm the actual font family with:

```sh
fc-match -f '%{family}\n' Arial
fc-match -f '%{family}\n' 'Arial:style=Bold'
```

Both matches should report Arial. The GitHub Actions job installs the Microsoft core fonts using Ubuntu's `ttf-mscorefonts-installer`.

`source/` contains the frozen tables. The first two entries in `scaling-render.sha256` bind the scaling inputs before plotting. Rendering refreshes the output checksums in that file for the local machine. `verify_render.py` checks the published figure labels, page dimensions and output formats without requiring identical image bytes across systems.

The main figures cover the workflow, performance, numerical and component replays, and scientific concordance. Figures S1–S4 show all performance pairs and fixed-state errors, cell and clone concordance, tree cross-scoring and event-level differences, and SNU601 DNA evaluation coverage. For the scaling results, the [stage table](source/scaling_stages.tsv) includes the event counts in `geno_events`. The archived-run entry point for rebuilding the source tables is `prepare.R`.
