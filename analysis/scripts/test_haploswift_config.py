import json
import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from haploswift_checkpoint import signature
from haploswift_config import compile_config, parse_simple_yaml
from haploswift_pipeline import ROOT, STAGES, Pipeline


class PublicConfigTest(unittest.TestCase):
    def example(self, filename):
        path = Path(ROOT) / "configs" / "examples" / filename
        return parse_simple_yaml(path.read_text())

    def test_examples_use_standalone(self):
        root = Path(ROOT)
        examples = sorted((root / "configs" / "examples").glob("*.yaml"))
        examples += sorted((root / "examples").rglob("*.yaml"))
        for path in examples:
            with self.subTest(filename=path.relative_to(root)):
                cfg = compile_config(parse_simple_yaml(path.read_text()))
                self.assertEqual(cfg["engine"], "standalone")
                self.assertEqual(cfg["pln_fit"], "reuse")

    def test_standalone_inference_inputs_and_checkpoint(self):
        public = self.example("infer.yaml")
        public["engine"] = "standalone"
        with tempfile.TemporaryDirectory() as tmp:
            public["output"]["directory"] = tmp
            for key in ("count_rds", "allele_rds", "cells"):
                path = Path(tmp, key)
                path.write_text(key)
                public["input"][key] = str(path)
            cfg = compile_config(public)
            pipeline = Pipeline(cfg)
            spec, reason = pipeline.spec("infer")
            self.assertIsNone(reason)
            self.assertIn(str(Path(ROOT, "analysis/scripts/run_core.R")), spec["cmd"])
            signed = cfg | spec["checkpoint_inputs"]
            self.assertNotEqual(signature("infer", signed), signature("infer", signed | {"engine": "fixed_v02"}))
            for stage in ("vcfprep", "allele"):
                prep, _ = pipeline.spec(stage)
                independent = cfg | prep["checkpoint_inputs"]
                self.assertEqual(independent["core_version"], signed["core_version"])
                self.assertNotEqual(signature(stage, independent),
                                    signature(stage, independent | {"engine": "fixed_v02"}))
            workers = {"round2": {"clone_bulk": 1, "expression": 2}}
            public.setdefault("resources", {})["stage_workers"] = workers
            limited = compile_config(public)
            limited_spec, _ = Pipeline(limited).spec("infer")
            self.assertEqual(json.loads(limited_spec["cmd"][-1]), workers)
            self.assertNotEqual(signature("infer", signed),
                                signature("infer", limited | limited_spec["checkpoint_inputs"]))
            Path(tmp, "cells").write_text("new cell selection")
            changed, _ = pipeline.spec("infer")
            self.assertNotEqual(signature("infer", signed), signature("infer", cfg | changed["checkpoint_inputs"]))

    def test_fastq_chemistry_read_layout(self):
        public = self.example("snu601.yaml")
        for chemistry, umi, whitelist, strand, clip in (
            ("10x_3pv2", 10, "737K-august-2016.txt", "Forward", 0),
            ("10x_3pv3", 12, "3M-february-2018.txt", "Forward", 0),
            ("10x_3pv3.1", 12, "3M-february-2018.txt", "Forward", 0),
            ("10x_3pv4", 12, "3M-3pgex-may-2023.txt", "Forward", 0),
            ("10x_5pv2_r2", 10, "737K-august-2016.txt", "Reverse", 0),
            ("10x_5pv2_pe", 10, "737K-august-2016.txt", "Forward", 39),
            ("10x_5pv3_r2", 12, "3M-5pgex-jan-2023.txt", "Reverse", 0),
            ("10x_5pv3_pe", 12, "3M-5pgex-jan-2023.txt", "Forward", 41),
        ):
            with self.subTest(chemistry=chemistry):
                public["input"]["chemistry"] = chemistry
                public["barcodes"]["whitelist"] = whitelist
                cfg = compile_config(public)
                with tempfile.TemporaryDirectory() as tmp:
                    cfg["outdir"] = tmp
                    with patch("haploswift_pipeline.resolve_star", return_value="STAR"):
                        command = Pipeline(cfg).spec("starsolo")[0]["cmd"]
                for flag, expected in (("--soloCBstart", "1"), ("--soloCBlen", "16"),
                                       ("--soloUMIstart", "17"), ("--soloUMIlen", str(umi)),
                                       ("--soloCBwhitelist", whitelist), ("--soloStrand", strand)):
                    self.assertEqual(command[command.index(flag) + 1], expected)
                reads = command.index("--readFilesIn")
                legacy = {k: v for k, v in cfg.items() if k not in ("solo_r1_clip", "solo_strand", "solo_read_order", "solo_barcode_mate")}
                if clip:
                    self.assertEqual(command[reads + 1:reads + 3], [cfg["fastq_r1"], cfg["fastq_r2"]])
                    self.assertEqual(command[command.index("--soloBarcodeMate") + 1], "1")
                    pos = command.index("--clip5pNbases") + 1
                    self.assertEqual(command[pos:pos + 2], [str(clip), "0"])
                else:
                    self.assertEqual(command[reads + 1:reads + 3], [cfg["fastq_r2"], cfg["fastq_r1"]])
                    self.assertNotIn("--soloBarcodeMate", command)
                    self.assertNotIn("--clip5pNbases", command)
                self.assertEqual(signature("starsolo", cfg) == signature("starsolo", legacy),
                                 strand == "Forward" and clip == 0)
        public["input"]["chemistry"] = "unknown"
        with self.assertRaisesRegex(ValueError, "FASTQ input"):
            compile_config(public)

    def test_gemx_whitelist_from_directory_or_explicit_file(self):
        public = self.example("snu601.yaml")
        public["barcodes"] = {"directory": "lists"}
        for chem, name in (("10x_3pv4", "3M-3pgex-may-2023_TRU.txt"),
                           ("10x_5pv3_pe", "3M-5pgex-jan-2023.txt")):
            public["input"]["chemistry"] = chem
            self.assertEqual(compile_config(public)["barcode_whitelist"], f"lists/{name}")
        public["barcodes"]["whitelist"] = "custom.txt"
        self.assertEqual(compile_config(public)["barcode_whitelist"], "custom.txt")

    def test_short_r1_cannot_complete_paired_alignment(self):
        public = self.example("snu601.yaml")
        with tempfile.TemporaryDirectory() as tmp:
            r1 = Path(tmp) / "short.fq.gz"
            with gzip.open(r1, "wt") as f:
                f.write("@r1\n" + "A" * 26 + "\n+\n" + "I" * 26 + "\n")
            public["input"].update(chemistry="10x_5pv2_pe", r1=str(r1))
            public["output"]["directory"] = tmp
            pipeline = Pipeline(compile_config(public))
            with patch("haploswift_pipeline.resolve_star", return_value="STAR"):
                self.assertFalse(pipeline.run_stage("starsolo"))
            self.assertIn("R2-only", pipeline.rows[-1]["note"])
            self.assertFalse((Path(tmp) / "checkpoints/starsolo.json").exists())

    def test_fastq_pileup_without_filtered_barcodes(self):
        cfg = compile_config(self.example("snu601.yaml"))
        with tempfile.TemporaryDirectory() as tmp:
            cfg["outdir"] = tmp
            spec, reason = Pipeline(cfg).spec("pileup")
            self.assertIsNone(spec)
            self.assertIn("no filtered cell barcodes", reason)

    def test_existing_engine_choices_still_compile(self):
        public = self.example("infer.yaml")
        public["engine"] = "standard"
        self.assertEqual(compile_config(public)["engine"], "standard")
        for engine in ("optimized", "fixed_v02"):
            public["engine"] = engine
            cfg = compile_config(public)
            self.assertEqual((cfg["engine"], cfg["pln_fit"]), ("fixed_v02", "reuse"))
            with tempfile.TemporaryDirectory() as tmp:
                cfg["outdir"] = tmp
                cmd = Pipeline(cfg).spec("infer")[0]["cmd"]
                self.assertIn(str(Path(ROOT, "analysis/legacy/pixi.toml")), cmd)

    def test_bam_requires_expression_counts(self):
        public = self.example("bam.yaml")
        del public["input"]["count_rds"]
        with self.assertRaisesRegex(ValueError, "count_rds"):
            compile_config(public)

    def test_bam_requires_index_without_rewriting_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            public = self.example("bam.yaml")
            public["output"]["directory"] = str(Path(tmp) / "run")
            for key in ("bam", "count_rds", "cells"):
                path = Path(tmp) / key
                path.write_text(key)
                public["input"][key] = str(path)
            spec, reason = Pipeline(compile_config(public)).spec("pileup")
            self.assertIsNone(spec)
            self.assertIn("BAI or CSI", reason)
            self.assertEqual((Path(tmp) / "bam").read_text(), "bam")

    def test_bam_export_uses_provided_cells_without_starsolo_outputs(self):
        cfg = compile_config(self.example("bam.yaml"))
        with tempfile.TemporaryDirectory() as outdir:
            cfg["outdir"] = outdir
            pipeline = Pipeline(cfg)
            with patch.object(pipeline, "inference_outcome", return_value={"status": "SUCCESS", "completed_round": 2}):
                command = pipeline.spec("export")[0]["cmd"]
        self.assertEqual(command[command.index("--barcodes") + 1], cfg["cells"])
        self.assertNotIn("--expression-dir", command)

    def test_input_mode_selects_stages(self):
        for filename, first in (("snu601.yaml", "starsolo"), ("bam.yaml", "pileup"),
                                ("infer.yaml", "infer")):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as outdir:
                cfg = compile_config(self.example(filename))
                cfg["outdir"] = outdir
                pipeline = Pipeline(cfg)
                with patch.object(pipeline, "run_stage", return_value=True) as run_stage:
                    self.assertEqual(pipeline.run(), 0)
                self.assertEqual([args[0] for args, _ in run_stage.call_args_list],
                                 STAGES[STAGES.index(first):])
