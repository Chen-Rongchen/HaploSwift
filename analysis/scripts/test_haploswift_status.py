import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from haploswift_checkpoint import write_marker
from haploswift_config import compile_config, parse_simple_yaml
from haploswift_pipeline import ROOT, Pipeline, load_config


class InferenceStatusTest(unittest.TestCase):
    def execute(self, out, reason=None, rc=0, round_number=None, completed_round=None, force=False):
        status = None
        if reason:
            status = {"status": "NO_CNV", "reason": reason, "message": "No CNV passes the filter"}
        if completed_round:
            status = {"status": "SUCCESS", "completed_round": completed_round,
                      "pln_fallbacks": {"reference_input": 1, "reference_error": 0}}
        pipeline = Pipeline({"outdir": str(out), "label": "test", "threads": 2,
                             "input_mode": "infer", "engine": "fixed_v02"},
                            only=None if reason else {"infer"}, force=force)
        code = [
            "from pathlib import Path",
            "print('No CNV remains after filtering by LLR')",
            f"out = Path({str(out)!r})",
            "(out / 'profile').mkdir(exist_ok=True)",
            "(out / 'numbat').mkdir(exist_ok=True)",
        ]
        if round_number:
            paths = pipeline.inference_outputs(
                {"status": "SUCCESS", "completed_round": round_number}
            )[1:]
            code.extend(f"Path({str(path)!r}).write_text('fixture')" for path in paths)
        if status:
            code.append(f"Path({str(pipeline.inference_status_path)!r}).write_text({json.dumps(status)!r})")
        code.append(f"raise SystemExit({rc})")
        command = [sys.executable, "-c", "\n".join(code)]
        with patch.object(pipeline, "spec", return_value=({"cmd": command, "outputs": []}, None)) as spec:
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
        for completed_round in (1, 2):
            with self.subTest(completed_round=completed_round), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp)
                code, row = self.execute(out, round_number=completed_round, completed_round=completed_round)
                self.assertEqual(code, 0)
                self.assertEqual(row["status"], "ok")
                marker = json.loads((out / "checkpoints/infer.json").read_text())
                self.assertEqual(marker["inference"]["completed_round"], completed_round)
                self.assertEqual(marker["inference"]["pln_fallbacks"]["reference_input"], 1)
                pipeline = Pipeline({"outdir": str(out), "label": "test", "threads": 2, "input_mode": "infer"})
                spec, _ = pipeline.spec("export")
                self.assertIn(str(out / f"numbat/clone_post_{completed_round}.tsv"), spec["cmd"])
                self.assertIn("--inference-status", spec["cmd"])

    def test_round_one_products_do_not_mask_a_failed_second_round(self):
        for rc, completed_round in ((2, None), (2, 1), (0, None), (0, 2)):
            with self.subTest(rc=rc, completed_round=completed_round), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp)
                code, _ = self.execute(out, round_number=1, completed_round=completed_round, rc=rc)
                self.assertEqual(code, 1)
                self.assertFalse((out / "checkpoints/infer.json").exists())
                self.assertTrue((out / "numbat/clone_post_1.tsv").is_file())
                self.assertFalse((out / "profile/inference_status.json").exists())

    def test_forced_retry_saves_previous_inference_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            self.assertEqual(self.execute(out, round_number=2, completed_round=2)[0], 0)
            package = out / "package"
            package.mkdir()
            (package / "old-delivery").touch()
            self.assertEqual(self.execute(out, round_number=1, completed_round=1, force=True)[0], 0)
            self.assertFalse((out / "numbat/clone_post_2.tsv").exists())
            self.assertEqual(len(list(out.glob("previous-inference-*/numbat/clone_post_2.tsv"))), 1)
            self.assertEqual(len(list(out.glob("previous-inference-*/package/old-delivery"))), 1)

    def test_legacy_success_uses_its_signed_second_round(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            pipeline = Pipeline({"outdir": str(out), "label": "test", "threads": 2, "input_mode": "infer"})
            pipeline.inference_status_path.parent.mkdir()
            pipeline.inference_status_path.write_text('{"status":"SUCCESS"}')
            self.assertIsNone(pipeline.inference_outcome(legacy=True))
            write_marker(tmp, "infer", pipeline.cfg, [out / "numbat/clone_post_2.tsv"])
            self.assertIsNone(pipeline.inference_outcome())
            self.assertEqual(pipeline.inference_outcome(legacy=True)["completed_round"], 2)

    def test_figures_require_the_round_used_for_current_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            pipeline = Pipeline({"outdir": str(out), "label": "test", "threads": 2, "input_mode": "infer"})
            manifest = out / "package/run/manifest.json"
            manifest.parent.mkdir(parents=True)
            manifest.write_text(json.dumps({
                "inference": {"completed_round": 1},
                "artifacts": {"inputs": [{"role": "inference_status"}]},
            }))
            self.assertIsNone(pipeline.spec("figures")[0])
            pipeline.inference_status_path.parent.mkdir()
            pipeline.inference_status_path.write_text('{"status":"SUCCESS","completed_round":2}')
            self.assertIsNone(pipeline.spec("figures")[0])
            pipeline.inference_status_path.write_text('{"status":"SUCCESS","completed_round":1}')
            self.assertIsNotNone(pipeline.spec("figures")[0])

    def test_redraw_selects_runtime_from_existing_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            pipeline = Pipeline({"outdir": tmp, "label": "test", "threads": 2, "engine": "standalone"})
            manifest = Path(tmp, "package/run/manifest.json")
            manifest.parent.mkdir(parents=True)
            for inference, environment in [
                ({}, "analysis/legacy/pixi.toml"),
                ({"implementation": "fixed_v02"}, "analysis/legacy/pixi.toml"),
                ({"implementation": "standalone"}, "pixi.toml"),
            ]:
                manifest.write_text(json.dumps({"inference": inference}))
                command = pipeline.spec("figures")[0]["cmd"]
                self.assertEqual(command[command.index("--manifest-path") + 1], str(Path(ROOT, environment)))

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
