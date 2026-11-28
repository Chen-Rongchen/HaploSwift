# HaploSwift v0.2.9

This Linux x86-64 release includes a reproducible 173-cell ATC2 tutorial, an optimized inference backend and paper figure sources. Start with prepared expression and phased allele counts, a coordinate-sorted indexed BAM plus matching expression counts, or paired 10x Chromium 3′ v2 reads. All shipped examples select `optimized`. Existing configurations that omit the engine retain the compatibility behavior.

The public CLI records the completed inference round and reports legal likelihood fallbacks. It reports `NO_CNV` when the LLR or entropy filter leaves no eligible events. The release fixes CNV burden for overlapping or multiallelic intervals and verifies both data-only and full deliveries. It also improves reference-panel validation, path handling and propagation of upstream failures.

The formal benchmark compared official Numbat 1.5.2 with the inference engine at `036d995d3f15606b04eaa3ceda416c9795c4a6a7`. The same source tree is available at `2dc78fa` for replay. It includes five TNBC1 pairs, three SNU601 pairs and three Melanoma 10K pairs. The distribution includes the per-arm records, schedules and input checksums, along with plotting code, source tables, and an executable replay procedure from archived inputs.

The release assets contain the paper figure archive, an ATC2 result preview and their SHA-256 checksums. The source tree contains the two Pixi lock files and example acquisition scripts. The release workflow verifies both locks, runs the Python and native regressions, completes the ATC2 scientific check and redraws the paper figures before creating the draft.

The release includes English documentation and diagnostics. Component licenses and attributions are listed in THIRD_PARTY_NOTICES.md.
