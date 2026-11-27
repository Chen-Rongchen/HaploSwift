import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from haploswift_checkpoint import marker_path, signature, write_marker
from haploswift_pipeline import Pipeline


class ExportInputsTest(unittest.TestCase):
    def test_export_references_the_inference_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            pipeline = Pipeline({"outdir": tmp, "label": "sample", "input_mode": "infer"})
            write_marker(tmp, "infer", pipeline.cfg, [], {"engine": "optimized"})
            with patch.object(pipeline, "inference_outcome", return_value={"status": "SUCCESS", "completed_round": 2}):
                cmd = pipeline.spec("export")[0]["cmd"]
            self.assertEqual(cmd[cmd.index("--inference-checkpoint") + 1],
                             str(marker_path(tmp, "infer")))

    def test_resume_uses_converted_inputs_and_refreshes_old_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            pipeline = Pipeline({"outdir": str(out), "label": "sample"})
            inputs = out / "inputs"
            inputs.mkdir()
            count = inputs / "count_mat.rds"
            allele = inputs / "df_allele.rds"
            count.touch()
            allele.touch()

            with patch.object(pipeline, "inference_outcome", return_value={"status": "SUCCESS", "completed_round": 2}):
                spec, reason = pipeline.spec("export")
            self.assertIsNone(reason)
            cmd = spec["cmd"]
            self.assertEqual(cmd[cmd.index("--count-rds") + 1], str(count))
            self.assertEqual(cmd[cmd.index("--allele-rds") + 1], str(allele))
            self.assertEqual(cmd[cmd.index("--allele-rds-copy") + 1], str(allele))
            self.assertNotEqual(signature("export", pipeline.cfg),
                                signature("export", pipeline.cfg | spec["checkpoint_inputs"]))


if __name__ == "__main__":
    unittest.main()
