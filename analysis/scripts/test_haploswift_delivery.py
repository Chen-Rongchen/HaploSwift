import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from verify_package import MANIFEST_FILES, REQUIRED_FIGURES


class DeliveryTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.package = self.root / "package"
        self.numbat = self.root / "numbat"
        self.numbat.mkdir()
        self.barcodes = self.root / "cells.tsv"
        self.barcodes.write_text("simple\ncomplex\nneutral\nmissing\n")
        self.clones = self.numbat / "clone_post_2.tsv"
        self.clones.write_text("cell\tcompartment_opt\tclone_opt\tp_cnv\n"
                               "simple\ttumor\t1\t.99\ncomplex\ttumor\t1\t.99\n"
                               "neutral\tnormal\t2\t.01\n")
        self.segments = self.numbat / "segs_consensus_2.tsv"
        self.segments.write_text(
            "CHROM\tseg_start\tseg_end\tseg_cons\tcnv_state\n"
            "1\t1\t100\t1a\tamp\n1\t101\t200\t1b\tneu\n"
            "1\t51\t150\t1c\tdel\n1\t201\t250\t1d\tloh\n"
            "2\t1\t100\t2a\tneu\n2\t21\t60\t2b\tbdel\n"
        )
        self.joint = self.numbat / "joint_post_2.tsv"
        self.joint.write_text(
            "cell\tCHROM\tseg_start\tseg_end\tseg\tcnv_state\tp_cnv\n"
            "simple\t1\t1\t100\t1a_amp\tamp\t.80\n"
            "simple\t1\t1\t100\t1a_amp\tamp\t.80\n"
            "simple\t1\t1\t100\t1a_bamp\tbamp\t.20\n"
            "simple\t1\t101\t200\t1b\tneu\t.01\n"
            "complex\t1\t1\t100\t1a_amp\tamp\t.80\n"
            "complex\t1\t51\t150\t1c\tdel\t.98\n"
            "complex\t1\t201\t250\t1d\tloh\t.94\n"
            "complex\t2\t1\t100\t2a\tneu\t.01\n"
            "complex\t2\t21\t60\t2b\tbdel\t.99\n"
            "neutral\t1\t201\t250\t1d\tloh\t.96\n"
        )

    def cli(self, script, *args, status=0):
        result = subprocess.run(
            [sys.executable, str(Path(__file__).with_name(script)), *map(str, args)],
            text=True, capture_output=True,
        )
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result.stdout

    def export(self, *args, status=0):
        return self.cli(
            "haploswift.py", "export", "--sample-id", "fixture",
            "--barcodes", self.barcodes, "--clone-post", self.clones,
            "--segments", self.segments, "--joint-post", self.joint,
            "--outdir", self.package, *args, status=status,
        )

    def verify(self, *args, status=0):
        return self.cli(
            "verify_package.py", "--package", self.package,
            "--numbat-dir", self.numbat, *args, status=status,
        )

    def manifest(self):
        qc, run = (json.loads((self.package / path).read_text()) for path in MANIFEST_FILES)
        self.assertEqual(qc, run)
        self.assertFalse(set(MANIFEST_FILES) & {entry["path"] for entry in run["artifacts"]["files"]})
        return run

    def test_data_export_and_interval_unions(self):
        self.export()
        manifest = self.manifest()
        self.assertEqual(manifest["delivery_mode"], "data")
        self.assertTrue(manifest["delivery_complete"])
        self.verify()
        with gzip.open(self.package / "metadata/cell_metadata.tsv.gz", "rt") as data:
            header = data.readline().strip().split("\t")
            ix = header.index("cnv_burden")
            burden = {fields[0]: fields[ix] for fields in (
                row.rstrip("\n").split("\t") for row in data
            )}
        self.assertEqual(burden, {
            "simple": "0.500000", "complex": "0.633333",
            "neutral": "0.000000", "missing": "",
        })
        with gzip.open(self.package / "cnv/cell_segment_states.tsv.gz", "rt") as data:
            self.assertEqual(data.readline().strip(), "cell_barcode\tsegment_id\tcnv_state\tp_cnv")
            self.assertTrue(all(len(row.strip().split("\t")) == 4 for row in data))

    def test_full_delivery_registration_detects_hash_and_provenance_changes(self):
        self.export("--delivery-mode", "full")
        manifest = self.manifest()
        self.assertEqual(manifest["delivery_mode"], "full")
        self.assertFalse(manifest["delivery_complete"])
        self.assertIn("missing: figures/", self.verify(status=1))
        for rel in REQUIRED_FIGURES:
            path = self.package / rel
            path.parent.mkdir(exist_ok=True)
            path.write_text(rel)
        self.cli("register_figures.py", "--package", self.package, "--numbat-dir", self.numbat)
        self.assertTrue(self.manifest()["delivery_complete"])
        self.verify()
        self.clones.write_text("changed inference input\n")
        self.assertIn("provenance changed: clone_post_2.tsv", self.verify(status=1))
        (self.package / REQUIRED_FIGURES[0]).write_text("changed figure\n")
        self.assertIn(f"hash mismatch: {REQUIRED_FIGURES[0]}", self.verify("--fix-status", status=1))
        self.assertFalse(self.manifest()["delivery_complete"])

    def test_old_copied_file_cannot_satisfy_new_export(self):
        source = self.root / "allele.rds"
        source.write_text("allele payload\n")
        self.export("--allele-rds-copy", source)
        self.verify()
        source.unlink()
        self.export("--allele-rds-copy", source, status=1)
        self.assertIn("not registered in manifest: allele/phased_allele_counts.rds",
                      self.verify(status=1))

    def test_export_uses_the_completed_round_in_current_status(self):
        status = self.root / "inference_status.json"
        checkpoint = self.root / "infer.json"
        checkpoint.write_text(json.dumps({"inference": {"completed_round": 2, "engine": "optimized"}}))
        status.write_text(json.dumps({"status": "FAILED", "completed_round": 1}))
        self.export("--inference-status", status, status=1)
        self.assertFalse((self.package / "run" / "manifest.json").exists())
        fallbacks = {"reference_input": 2, "reference_error": 0}
        status.write_text(json.dumps({"status": "SUCCESS", "completed_round": 1, "pln_fallbacks": fallbacks}))
        for attr in ("clones", "segments", "joint"):
            old = getattr(self, attr)
            new = old.with_name(old.name.replace("_2.", "_1."))
            old.rename(new)
            setattr(self, attr, new)
        self.export("--inference-status", status, "--inference-checkpoint", checkpoint)
        self.assertEqual(self.manifest()["inference"], {
            "completed_round": 1, "engine": "optimized", "pln_fallbacks": fallbacks,
        })
        for rel in REQUIRED_FIGURES:
            path = self.package / rel
            path.parent.mkdir(exist_ok=True)
            path.write_text(rel)
        self.cli("register_figures.py", "--package", self.package, "--numbat-dir", self.numbat)
        self.verify()
        self.assertIn("joint_post_1.tsv", self.manifest()["figure_provenance"])
        self.assertNotIn("joint_post_2.tsv", self.manifest()["figure_provenance"])


if __name__ == "__main__":
    unittest.main()
