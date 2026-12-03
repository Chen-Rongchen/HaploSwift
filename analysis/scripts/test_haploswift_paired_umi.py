"""Both aligned mates cover the same SNP. Count each cell/UMI once."""
import gzip
import random
import subprocess
import tempfile
import unittest
from pathlib import Path

from haploswift_config import compile_config
from haploswift_pipeline import Pipeline


def run(command):
    return subprocess.run(command, check=True, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True).stdout


def matrix_entries(path):
    with path.open() as source:
        data = (line for line in source if not line.startswith("%"))
        dimensions = tuple(map(int, next(data).split()))
        entries = {tuple(map(int, fields[:2])): int(fields[2])
                   for fields in (line.split() for line in data)}
    return dimensions, entries


class PairedAlleleCountingTest(unittest.TestCase):
    def test_overlapping_mates_preserve_molecule_counts(self):
        rng = random.Random(71)
        genome = "".join(rng.choices("ACGT", k=32000))
        snp = 1860  # zero-based in the sequence
        alt = next(base for base in "ACGT" if base != genome[snp])
        alt_genome = genome[:snp] + alt + genome[snp + 1:]
        cb_list = sorted({"".join(rng.choices("ACGT", k=16)) for _ in range(128)})
        umis = []
        while len(umis) < 32:
            umi = "".join(rng.choices("ACGT", k=12))
            if all(sum(a != b for a, b in zip(umi[:10], u[:10])) >= 3 for u in umis):
                umis.append(umi)

        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            index = base / "index"
            index.mkdir()
            (base / "reference.fa").write_text(">chr1\n" + genome + "\n")
            (base / "genes.gtf").write_text(
                'chr1\tfixture\texon\t1001\t3000\t.\t+\t.\tgene_id "G"; transcript_id "T";\n')
            (base / "whitelist").write_text("\n".join(cb_list) + "\n")
            (base / "site.vcf").write_text(
                "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=32000>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                f"chr1\t{snp + 1}\t.\t{genome[snp]}\t{alt}\t.\tPASS\t.\n")
            run(["STAR", "--runMode", "genomeGenerate", "--runThreadN", "2",
                 "--genomeDir", str(index), "--genomeFastaFiles", str(base / "reference.fa"),
                 "--sjdbGTFfile", str(base / "genes.gtf"), "--genomeSAindexNbases", "5",
                 "--genomeChrBinNbits", "12", "--outFileNamePrefix", str(base) + "/"])

            for chemistry, umi_length, clip in (("10x_5pv2_pe", 10, 39), ("10x_5pv3_pe", 12, 41)):
                with self.subTest(chemistry=chemistry):
                    folder = base / chemistry
                    folder.mkdir()
                    r1, r2 = folder / "r1.fq.gz", folder / "r2.fq.gz"
                    with gzip.open(r1, "wt") as first, gzip.open(r2, "wt") as second:
                        for cell, cb in enumerate(cb_list):
                            for i, umi in enumerate(umis):
                                template = alt_genome if i % 2 else genome
                                read1 = cb + umi[:umi_length] + "TTTCTTATATGGG" + template[1810:1870]
                                read2 = template[1815:1905].translate(str.maketrans("ACGT", "TGCA"))[::-1]
                                for dest, seq in ((first, read1), (second, read2)):
                                    dest.write(f"@{cell}_{i}\n{seq}\n+\n" + "I" * len(seq) + "\n")
                    config = compile_config({
                        "sample_id": "test", "threads": 2, "output": {"directory": str(folder)},
                        "reference": {"star_index": str(index)}, "barcodes": {"whitelist": str(base / "whitelist")},
                        "input": {"mode": "fastq", "chemistry": chemistry, "r1": str(r1), "r2": str(r2)},
                    })
                    pipeline = Pipeline(config)
                    spec, _ = pipeline.spec("starsolo")
                    bam = Path(spec["outputs"][0])
                    bam.parent.mkdir(parents=True, exist_ok=True)
                    run(spec["cmd"])
                    run(["samtools", "index", str(bam)])
                    records = run(["samtools", "view", "-f", "2", str(bam), f"chr1:{snp + 1}-{snp + 1}"])
                    observed = set()
                    for line in records.splitlines():
                        fields = line.split("\t")
                        cell, u = map(int, fields[0].split("_"))
                        first_mate = bool(int(fields[1]) & 64)
                        tags = {s[:2]: s[5:] for s in fields[11:]}
                        self.assertEqual((tags["CB"], tags["UB"]), (cb_list[cell], umis[u][:umi_length]))
                        self.assertEqual((int(fields[3]), fields[5]),
                                         (1811, f"{clip}S60M") if first_mate else (1816, "90M"))
                        offset = snp - 1810 + clip if first_mate else snp - 1815
                        self.assertEqual(fields[9][offset], alt if u % 2 else genome[snp])
                        observed.add((cell, u, first_mate))
                    self.assertEqual(len(observed), len(cb_list) * len(umis) * 2)
                    counts = folder / "counts"
                    run(["cellsnp-lite", "-s", str(bam), "-b", str(base / "whitelist"),
                         "-T", str(base / "site.vcf"), "-O", str(counts), "--minCOUNT", "1",
                         "--cellTAG", "CB", "--UMItag", "UB", "-p", "2"])
                    self.assertEqual((counts / "cellSNP.samples.tsv").read_text().splitlines(), cb_list)
                    for metric, expected in (("DP", 32), ("AD", 16)):
                        dims, entries = matrix_entries(counts / f"cellSNP.tag.{metric}.mtx")
                        self.assertEqual(dims, (1, len(cb_list), len(cb_list)))
                        self.assertEqual(entries, {(1, c): expected for c in range(1, len(cb_list) + 1)})
