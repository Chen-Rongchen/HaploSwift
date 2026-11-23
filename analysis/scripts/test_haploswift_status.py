import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from haploswift_config import compile_config, parse_simple_yaml
from haploswift_pipeline import ROOT, Pipeline, load_config


class InferenceStatusTest(unittest.TestCase):
    def execute(self, out, reason=None, rc=0, complete=False):
        status = {"status": "NO_CNV", "reason": reason, "message": "No CNV passes the filter"}
        profile = out / "profile"
        result = out / "clone_post_2.tsv"
        command = [sys.executable, "-c", '\n'.join([
            "from pathlib import Path",
            "print('No CNV remains after filtering by LLR')",
            f"Path({str(profile)!r}).mkdir(exist_ok=True)",
            f"Path({str(profile / 'inference_status.json')!r}).write_text({json.dumps(status)!r})" if reason else "pass",
            f"Path({str(result)!r}).write_text('cell\\n')" if complete else "pass",
            f"raise SystemExit({rc})",
        ])]
        pipeline = Pipeline({"outdir": str(out), "label": "test", "threads": 2,
                             "input_mode": "infer", "engine": "fixed_v02"},
                            only=None if reason else {"infer"})
        with patch.object(pipeline, "spec", return_value=({"cmd": command, "outputs": [result]}, None)) as spec:
            exit_code = pipeline.run()
            spec.assert_called_once_with("infer")
        return exit_code, pipeline.rows[0]

    def test_negative_is_terminal_and_can_resume(self):
        for reason in ("llr", "entropy"):
            with self.subTest(reason=reason), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp)
                code, row = self.execute(out, reason=reason)
                self.assertEqual(code, 0)
                self.assertEqual(row["status"], "NO_CNV")
                self.assertTrue(row["note"].startswith(reason + ":"))
                with patch("haploswift_pipeline.subprocess.Popen", side_effect=AssertionError("checkpoint ran inference again")):
                    self.assertEqual(self.execute(out, reason=reason)[1]["status"], "NO_CNV")

    def test_log_text_cannot_override_exit_status_or_missing_output(self):
        for reason, rc, expected in (("llr", 2, "FAILED(rc=2)"), (None, 0, "INCOMPLETE")):
            with self.subTest(reason=reason, rc=rc), tempfile.TemporaryDirectory() as tmp:
                code, row = self.execute(Path(tmp), reason=reason, rc=rc)
                self.assertEqual(code, 1)
                self.assertEqual(row["status"], expected)
                self.assertFalse((Path(tmp) / "checkpoints/infer.json").exists())

    def test_completed_inference_keeps_its_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            code, row = self.execute(out, complete=True)
            self.assertEqual(code, 0)
            self.assertEqual(row["status"], "ok")
            self.assertTrue((out / "checkpoints/infer.json").is_file())

    def test_all_entry_modes_reject_hg19(self):
        for name in ("snu601.yaml", "bam.yaml", "infer.yaml"):
            public = parse_simple_yaml((Path(ROOT) / "configs/examples" / name).read_text())
            with self.subTest(example=name):
                public.setdefault("reference", {})["genome"] = "hg19"
                with self.assertRaisesRegex(ValueError, "GRCh38/hg38"):
                    compile_config(public)
                public["reference"]["genome"] = "GRCh38"
                self.assertEqual(compile_config(public)["genome"], "hg38")
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "config.json"
            config.write_text(json.dumps({"label": "x", "outdir": tmp, "threads": 2, "genome": "hg19"}))
            with self.assertRaisesRegex(ValueError, "GRCh38/hg38"):
                load_config(config, {})
