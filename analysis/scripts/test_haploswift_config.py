import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from haploswift_config import compile_config, parse_simple_yaml
from haploswift_pipeline import ROOT, STAGES, Pipeline


class PublicConfigTest(unittest.TestCase):
    def example(self, filename):
        path = Path(ROOT) / "configs" / "examples" / filename
        return parse_simple_yaml(path.read_text())

    def test_optimized_examples_compile(self):
        root = Path(ROOT)
        examples = sorted((root / "configs" / "examples").glob("*.yaml"))
        examples += sorted((root / "examples").rglob("*.yaml"))
        for path in examples:
            with self.subTest(filename=path.relative_to(root)):
                cfg = compile_config(parse_simple_yaml(path.read_text()))
                self.assertEqual(cfg["engine"], "fixed_v02")
                self.assertEqual(cfg["pln_fit"], "reuse")

    def test_existing_engine_choices_still_compile(self):
        public = self.example("infer.yaml")
        del public["engine"]
        self.assertEqual(compile_config(public)["engine"], "standard")
        public["engine"] = "fixed_v02"
        self.assertEqual(compile_config(public)["pln_fit"], "reuse")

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
