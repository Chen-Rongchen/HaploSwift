import gzip
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from haploswift_config import compile_config, parse_simple_yaml
from haploswift_pipeline import ROOT, Pipeline
from hs_reference_check import check_reference_consistency


@unittest.skipUnless(all(shutil.which(name) for name in ("samtools", "bcftools", "cellsnp-lite", "STAR", "Rscript")),
                     "Requires the upstream commands from the Pixi environment")
class PublicUpstreamTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temporary = tempfile.TemporaryDirectory(prefix="hs upstream '")
        cls.addClassCleanup(temporary.cleanup)
        cls.root = Path(temporary.name)
        cls.binaries = {}
        for name in ("samtools", "bcftools", "cellsnp-lite", "Rscript"):
            alias = cls.root / f"custom {name}"
            alias.symlink_to(shutil.which(name))
            cls.binaries[name] = str(alias)
        cls.binaries["cellsnp"] = cls.binaries.pop("cellsnp-lite")
        cls.binaries["rscript"] = cls.binaries.pop("Rscript")

        # Use 22 short references and 20 sites per chromosome to test prefix handling.
        cls.bam = cls.root / "reads and tags.bam"
        sam = cls.root / "fixture.sam"
        header = ["@HD\tVN:1.6\tSO:coordinate"]
        header.extend(f"@SQ\tSN:{chrom}\tLN:10000" for chrom in range(1, 23))
        records = []
        for chrom in range(1, 23):
            for index, base in enumerate("AACCGG"):
                records.append(
                    f"r-{chrom}-{index}\t0\t{chrom}\t1\t60\t30M\t*\t0\t0\t"
                    f"{base * 30}\t{'I' * 30}\tCB:Z:AAAA-1\tUB:Z:UMI{index}"
                )
        sam.write_text("\n".join(header + records) + "\n")
        cls.command("samtools", "view", "-b", "-o", cls.bam, sam)
        cls.command("samtools", "index", cls.bam)
        cls.barcodes = cls.root / "bar codes.tsv"
        cls.barcodes.write_text("AAAA-1\n")
        cls.vcf = cls.root / "sites all.vcf"
        cls.write_vcf(cls.vcf, [str(chrom) for chrom in range(1, 23)])
        cls.indexed_vcf = cls.root / "sites indexed.vcf.gz"
        cls.command("bcftools", "view", "-Oz", "-o", cls.indexed_vcf, cls.vcf)
        cls.command("bcftools", "index", cls.indexed_vcf)
        cls.panel = cls.root / "Eagle panel"
        cls.panel.mkdir()
        panel_vcf = cls.root / "panel source.vcf"
        for chrom in range(1, 23):
            prefixed = f"chr{chrom}"
            cls.write_vcf(panel_vcf, [prefixed])
            target = cls.panel / f"{prefixed}.genotypes.bcf"
            cls.command("bcftools", "view", "-Ob", "-o", target, panel_vcf)
            cls.command("bcftools", "index", target)

    @classmethod
    def command(cls, name, *args):
        return subprocess.run(
            [cls.binaries[name], *map(str, args)], check=True, capture_output=True, text=True)

    @staticmethod
    def write_vcf(path, chromosomes, alt="C"):
        with path.open("w") as handle:
            handle.write("##fileformat=VCFv4.2\n")
            for chrom in chromosomes:
                handle.write(f"##contig=<ID={chrom},length=10000>\n")
            handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for chrom in chromosomes:
                for position in range(5, 25):
                    handle.write(f"{chrom}\t{position}\t.\tA\t{alt}\t.\tPASS\t.\n")

    def public_config(self, mode):
        example = "bam.yaml" if mode == "bam" else "snu601.yaml"
        config = parse_simple_yaml((Path(ROOT) / "configs/examples" / example).read_text())
        config["sample_id"] = "sample ' one"
        config["output"]["directory"] = str(self.root / f"{mode} output")
        config["resources"]["threads"] = 1
        config["reference"].update(snp_vcf=str(self.indexed_vcf), eagle_panel=str(self.panel))
        config["binaries"] = self.binaries.copy()
        return config

    def test_reference_with_and_without_an_index(self):
        cfg = {"bam": str(self.bam), "paneldir": str(self.panel),
               "input_mode": "bam", **self.binaries}
        for vcf in (self.indexed_vcf, self.vcf):
            with self.subTest(vcf=vcf):
                self.assertIsNone(check_reference_consistency(cfg | {"snp_vcf": str(vcf)}))
        wrong = self.root / "wrong alleles.vcf"
        self.write_vcf(wrong, [str(chrom) for chrom in range(1, 23)], alt="G")
        self.assertIn("20/20 sampled 1 sites are absent", check_reference_consistency(
            cfg | {"snp_vcf": str(wrong)}))

    def test_eagle_panel_with_optional_contig_length(self):
        panel = self.root / "optional length panel"
        panel.mkdir()
        for original in self.panel.iterdir():
            if not original.name.startswith("chr1."):
                (panel / original.name).symlink_to(original)
        source = panel / "chr1.vcf"
        target = panel / "chr1.genotypes.bcf"
        cfg = dict(self.binaries, bam=str(self.bam), snp_vcf=str(self.indexed_vcf),
                   paneldir=str(panel))
        for declaration, error in (("ID=chr1", None), ("ID=chr1,length=9999", "!= panel 9999"),
                                   ("ID=other,length=10000", "lacks contig chr1")):
            self.write_vcf(source, ["chr1"])
            text = source.read_text().replace("ID=chr1,length=10000", declaration)
            if declaration.startswith("ID=other"):
                text = text.replace("\nchr1\t", "\nother\t")
            source.write_text(text)
            self.command("bcftools", "view", "-Ob", "-o", target, source)
            self.command("bcftools", "index", "-f", target)
            result = check_reference_consistency(cfg)
            if error is None:
                self.assertIsNone(result)
            else:
                self.assertIn(error, result)

    def test_bam_counts_route_runs_pileup_with_custom_commands(self):
        public = self.public_config("bam")
        expression = self.root / "provided counts.rds"
        self.command("rscript", "--vanilla", "-e",
                     "saveRDS(matrix(1L, dimnames=list('gene1', 'AAAA-1')), commandArgs(TRUE)[1])",
                     expression)
        public["input"].update(bam=str(self.bam), cells=str(self.barcodes),
                               count_rds=str(expression))
        pipeline = Pipeline(compile_config(public), only={"pileup"})
        spec, reason = pipeline.spec("pileup")
        self.assertIsNone(reason)
        self.assertEqual(spec["cmd"][:5],
                         [self.binaries["cellsnp"], "-s", str(self.bam), "-b", str(self.barcodes)])
        self.assertEqual(pipeline.run(), 0)
        self.assertTrue(all(Path(path).stat().st_size > 0 for path in spec["outputs"]))
        depth = Path(spec["outputs"][2])
        matrix_dims = next(line.split() for line in depth.read_text().splitlines()
                           if not line.startswith("%"))
        self.assertEqual(matrix_dims, ["440", "1", "440"])
        self.assertTrue(pipeline.run_stage("vcfprep"))
        target = Path(pipeline.outdir) / "phasing" / f"{pipeline.label}_chr1.vcf.gz"
        rows = self.command("bcftools", "query", "-f", "%CHROM\n", target).stdout.splitlines()
        self.assertEqual(set(rows), {"chr1"})

        # Use a small phased table to isolate counts and allele conversion in BAM mode.
        out = Path(pipeline.outdir)
        allele = out / f"{pipeline.label}_allele_counts.tsv.gz"
        with gzip.open(allele, "wt") as handle:
            handle.write("cell\tsnp_id\tCHROM\tPOS\tREF\tALT\tAD\tDP\tGT\tcM\n")
            handle.write("AAAA-1\t1_5_A_C\tchr1\t5\tA\tC\t2\t4\t0|1\t0.1\n")
        convert, reason = pipeline.spec("convert")
        self.assertIsNone(reason)
        self.assertEqual(convert["cmd"][0], self.binaries["rscript"])
        self.assertEqual(convert["cmd"][-2:], [str(expression), str(self.barcodes)])
        self.assertTrue(pipeline.run_stage("convert"))

    def test_fastq_route_passes_star_outputs_to_the_shared_stages(self):
        public = self.public_config("fastq")
        r1 = str(self.root / "short R1.fastq.gz")
        r2 = str(self.root / "short R2.fastq.gz")
        public["input"].update(r1=r1, r2=r2)
        cfg = compile_config(public)
        cfg["star_binary"] = shutil.which("STAR")
        pipeline = Pipeline(cfg)
        star, reason = pipeline.spec("starsolo")
        self.assertIsNone(reason)
        self.assertEqual(Path(star["cmd"][0]).name, "STAR")
        read_index = star["cmd"].index("--readFilesIn")
        self.assertEqual(star["cmd"][read_index + 1:read_index + 3], [r2, r1])

        # Simulate completed STARsolo output and run index creation and shared pileup.
        bam = Path(star["outputs"][0])
        barcodes = bam.parent / "Solo.out" / "Gene" / "filtered" / "barcodes.tsv"
        barcodes.parent.mkdir(parents=True)
        shutil.copyfile(self.barcodes, barcodes)
        shutil.copyfile(self.bam, bam)
        index, reason = pipeline.spec("bamindex")
        self.assertIsNone(reason)
        self.assertEqual(index["cmd"][0], self.binaries["samtools"])
        self.assertTrue(pipeline.run_stage("bamindex"))
        pileup, reason = pipeline.spec("pileup")
        self.assertIsNone(reason)
        self.assertEqual(pileup["cmd"][1:5], ["-s", str(bam), "-b", str(barcodes)])
        self.assertTrue(pipeline.run_stage("pileup"))
        for stage in ("vcfprep", "phase", "allele", "convert"):
            with self.subTest(stage=stage):
                spec, reason = pipeline.spec(stage)
                self.assertIsNone(reason)
                self.assertEqual(spec["cmd"][0], self.binaries["rscript"])
