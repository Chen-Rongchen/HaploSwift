import csv
import gzip
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from haploswift_config import parse_simple_yaml, compile_config
from haploswift_pipeline import Pipeline
from haploswift_export import export_public, add_export_arguments, _map5
from argparse import ArgumentParser


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        config = Path(__file__).resolve().parents[2] / "configs/examples/snu668_28GiB.yaml"
        self.public = parse_simple_yaml(config.read_text())

    def test_reject_invalid_limits(self):
        for invalid in (0, -1, True, 1.25, "8G", None):
            self.public["resources"]["bamsort_ram"] = invalid
            with self.assertRaisesRegex(ValueError, "bamsort_ram"):
                compile_config(self.public)
        self.public["resources"]["bamsort_ram"] = 100
        self.public["input"]["mode"] = "infer"
        with self.assertRaisesRegex(ValueError, "FASTQ"):
            compile_config(self.public)

    @unittest.skipUnless(shutil.which("STAR"), "Requires STAR")
    def test_star_arguments(self):
        for value in (8589934592, 60000000000):
            cfg = json.loads(json.dumps(compile_config(self.public)))
            cmd = Pipeline(cfg).spec("starsolo")[0]["cmd"]
            self.assertEqual(cmd[cmd.index("--limitBAMsortRAM")+1], str(value))
            self.public["resources"].pop("bamsort_ram", None)

    def test_map5_for_archived_tables(self):
        row = dict(p_neu="0.1", p_loh="0.1", p_del="0.1", p_amp="0.1",
                   p_bamp="0.1", p_bdel="0.5", cnv_state_map="bdel")
        self.assertEqual(_map5(row), "neu")
        self.assertEqual(_map5(dict(row, p_neu="NA")), "loh")
        self.assertEqual(_map5(dict(row, p_del="0.15")), "del")
        self.assertEqual(_map5(dict(row, p_bamp="0.3")), "bamp")
        self.assertEqual(_map5({"cnv_state_map_5": "amp"}), "amp")
        self.assertEqual(_map5({"p_neu": "1"}), "")

    def test_export_selected_row_and_tie(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p/"bars").write_text("A\nB\nC\n")
            (p/"clones").write_text("cell\nA\nB\n")
            (p/"segments").write_text("CHROM\tseg_start\tseg_end\tseg_cons\n2\t1\t100\t2b\n")
            (p/"joint").write_text(
                "cell\tCHROM\tseg_start\tseg_end\tseg\tcnv_state\tp_cnv\tcnv_state_map\tdirection_map\tcnv_state_map_5\n"
                "A\t2\t1\t100\t2b_amp\tamp\t0.4\tneu\trelative_baseline\tneu\n"
                "A\t2\t1\t100\t2b_bamp\tbamp\t0.6\tbamp\trelative_gain\tbamp\n"
                "B\t2\t1\t100\t2b_amp\tamp\t0.5\tloh\trelative_baseline\tloh\n"
                "B\t2\t1\t100\t2b_bamp\tbamp\t0.5\tbamp\trelative_gain\tbamp\n")
            parser = ArgumentParser()
            add_export_arguments(parser)
            args = parser.parse_args(["--barcodes",str(p/"bars"),"--sample-id","test",
                "--segments",str(p/"segments"),"--joint-post",str(p/"joint"),
                "--clone-post",str(p/"clones"),"--outdir",str(p/"out")])
            self.assertEqual(export_public(args), 0)
            with gzip.open(p/"out/cnv/cell_segment_final.tsv.gz", "rt") as stream:
                header, a, b = csv.reader(stream, delimiter="\t")
                self.assertEqual(header[-1], "cnv_state_map_5")
                self.assertEqual(header[:3], ["cell_barcode","segment_id","cnv_state"])
                self.assertEqual(a[2:], ["bamp","2b_bamp","bamp","relative_gain","bamp"])
                self.assertEqual(b[2:], ["amp","2b_amp","loh","relative_baseline","loh"])
