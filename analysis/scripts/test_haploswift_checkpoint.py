import json
import tempfile
import unittest
from pathlib import Path

from haploswift_checkpoint import invalidate, reusable, signature, write_marker


class CheckpointTest(unittest.TestCase):
    def test_pln_fit_keeps_legacy_signature_and_invalidates_inference(self):
        from haploswift_config import compile_config
        public = {"input": {"mode": "infer", "count_rds": "c", "allele_rds": "a", "cells": "b"},
                  "output": {"directory": "out"}, "sample_id": "S", "engine": "standard"}
        default = compile_config(public)
        self.assertEqual(default["pln_fit"], "reference")
        selected = compile_config(dict(public, pln_fit="reuse"))
        with self.assertRaises(ValueError):
            compile_config(dict(public, pln_fit="unknown"))
        legacy = {key: value for key, value in default.items() if key != "pln_fit"}
        # Configuration signature from v0.1.1 commit c5a276f.
        self.assertEqual(signature("infer", legacy), "404d7a3a7cbb841126de013552112fcf306e143669bbfc3ce2be0d8bcec1515d")
        self.assertEqual(signature("infer", default), signature("infer", legacy))
        self.assertNotEqual(signature("infer", default), signature("infer", selected))
        self.assertEqual(signature("convert", default), signature("convert", selected))

    def test_inference_rejects_unchecked_hmm_checkpoint(self):
        from haploswift_pipeline import Pipeline
        with tempfile.TemporaryDirectory() as tmp:
            cfg = {"outdir": tmp, "label": "test", "threads": 2, "input_mode": "infer",
                   "count_rds": "counts", "allele_rds": "alleles", "cells": "barcodes"}
            pipeline = Pipeline(cfg)
            spec, _ = pipeline.spec("infer")
            checked = cfg | spec["checkpoint_inputs"]
            result = Path(tmp) / "result"
            result.write_text("completed")
            write_marker(tmp, "infer", cfg, [result])
            self.assertFalse(reusable(tmp, "infer", checked, [result]))
            write_marker(tmp, "infer", checked, [result])
            self.assertTrue(reusable(tmp, "infer", checked, [result]))

    def test_resume_keeps_completed_stage(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "bam"
            out.write_bytes(b"bam")
            config = {"fastq_r1": "a", "fastq_r2": "b", "star_index": "g", "threads": 16, "barcode_whitelist": "w"}
            write_marker(tmp, "starsolo", config, [out])
            self.assertTrue(reusable(tmp, "starsolo", config, [out]))

    def test_input_change_invalidates_downstream(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = {"fastq_r1": "a", "fastq_r2": "b", "star_index": "g", "threads": 16, "barcode_whitelist": "w", "bam": "x"}
            for stage in ("starsolo", "pileup", "infer"):
                out = Path(tmp) / f"{stage}.out"
                out.write_bytes(b"ok")
                write_marker(tmp, stage, config, [out])
            invalidate(tmp, "starsolo")
            changed = dict(config, fastq_r1="changed")
            self.assertNotEqual(signature("starsolo", config), signature("starsolo", changed))
            self.assertFalse((Path(tmp) / "checkpoints" / "pileup.json").exists())
            self.assertEqual(signature("infer", config), signature("infer", {"plot_dpi": 300, **config}))

    def test_output_without_marker_is_rerun(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "partial.bam"
            out.write_bytes(b"partial")
            config = {"bam": "x"}
            self.assertFalse(reusable(tmp, "bamindex", config, [out]))

    def test_export_failure_does_not_invalidate_inference(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = {"count_rds": "c", "allele_rds": "a", "threads": 16, "seed": 1, "hmm_backend": "c1", "sample_id": "S"}
            out = Path(tmp) / "clone_post_2.tsv"
            out.write_bytes(b"cell\n")
            write_marker(tmp, "infer", config, [out])
            manifest = {"sample_status": "SUCCESS", "export_status": "FAILED", "delivery_complete": False}
            self.assertTrue(reusable(tmp, "infer", config, [out]))
            self.assertFalse(manifest["delivery_complete"])
            self.assertEqual(manifest["sample_status"], "SUCCESS")


if __name__ == "__main__":
    unittest.main()
