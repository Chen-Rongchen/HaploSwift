"""Fail before pileup when BAM, SNP VCF, and Eagle panel are not one assembly.

Contig names may differ. Coordinates and REF/ALT alleles may not. A filename
containing hg38 is ignored; contig length and sampled alleles decide.
"""

import os
import subprocess

AUTOSOMES = {str(i) for i in range(1, 23)}
PRIMARY = AUTOSOMES | {"X", "Y", "MT"}
QUERY_FORMAT = "%CHROM\t%POS\t%REF\t%ALT\n"


def check_reference_consistency(cfg):
    if not cfg.get("reference_check", True):
        return None
    bam = cfg.get("bam", "")
    vcf = cfg.get("snp_vcf", "")
    panel = cfg.get("paneldir", "")
    if not bam or not vcf or not panel:
        return "reference check: pileup requires bam, snp_vcf, and paneldir"
    bcf = cfg.get("bcftools", "bcftools")
    sam = cfg.get("samtools", "samtools")
    try:
        bam_sq = _sequence_dictionary(sam, bam)
        vcf_sq = _contig_lengths(bcf, vcf)
    except (subprocess.CalledProcessError, KeyError, ValueError) as exc:
        return f"reference check: cannot read BAM/VCF headers ({exc})"
    if not vcf_sq:
        return f"reference check: {vcf} has no ##contig length records"

    bam_by = {_norm(name): (name, length) for name, length in bam_sq.items()}
    bad = []
    for chrom, length in vcf_sq.items():
        key = _norm(chrom)
        if key not in PRIMARY:
            continue
        hit = bam_by.get(key)
        if hit is None or hit[1] != length:
            bad.append(f"{chrom}:{length} vs BAM {hit}")
        elif cfg.get("input_mode") == "bam" and key in AUTOSOMES and hit[0] != chrom:
            return f"BAM 与 SNP VCF 的染色体名称必须一致：{hit[0]} / {chrom}"
        if len(bad) >= 3:
            break
    if bad:
        return "reference check: SNP contig lengths differ from BAM: " + "; ".join(bad)

    for number in range(1, 23):
        matches = [name for name in vcf_sq if _norm(name) == str(number)]
        if len(matches) != 1:
            return f"reference check: expected one chr{number} contig in {vcf}"
        name = matches[0]
        src = os.path.join(panel, f"{name}.genotypes.bcf")
        if not os.path.exists(src):
            return f"reference check: Eagle panel missing {src}"
        try:
            panel_sq = _contig_lengths(bcf, src)
        except subprocess.CalledProcessError as exc:
            return f"reference check: cannot read {src} ({exc})"
        if name in panel_sq and panel_sq[name] != vcf_sq[name]:
            return f"reference check: {name} length {vcf_sq[name]} != panel {panel_sq[name]}"
        rows = _sample_sites(bcf, vcf, name)
        if isinstance(rows, str):
            return rows
        region = f"{name}:{rows[0][1]}-{rows[-1][1]}"
        panel_rows = subprocess.run(
            [bcf, "query", "-r", region, "-f", QUERY_FORMAT, src],
            check=True, capture_output=True, text=True).stdout.splitlines()
        panel_set = {tuple(row.split("\t")) for row in panel_rows}
        missing = [row for row in rows if tuple(row) not in panel_set]
        if missing:
            return (f"reference check: {len(missing)}/{len(rows)} sampled {name} sites "
                    f"are absent from {src}; first {missing[0]}")
    return None


def _sequence_dictionary(samtools, bam):
    proc = subprocess.run([samtools, "view", "-H", bam], check=True,
                          capture_output=True, text=True)
    out = {}
    for line in proc.stdout.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = dict(item.split(":", 1) for item in line.split("\t")[1:] if ":" in item)
        out[fields["SN"]] = int(fields["LN"])
    return out


def _contig_lengths(bcftools, path):
    proc = subprocess.run([bcftools, "view", "-h", path], check=True,
                          capture_output=True, text=True)
    out = {}
    for line in proc.stdout.splitlines():
        if not line.startswith("##contig"):
            continue
        body = line.split("<", 1)[1].rstrip(">")
        fields = dict(item.split("=", 1) for item in body.split(",") if "=" in item)
        if "length" in fields:
            out[fields["ID"]] = int(fields["length"])
    return out


def _sample_sites(bcftools, vcf, name):
    region = f"{name}:1-5000000"
    sample = subprocess.run([bcftools, "query", "-r", region, "-f", QUERY_FORMAT, vcf],
                            check=False, capture_output=True, text=True)
    if sample.returncode or not sample.stdout:
        sample = subprocess.run([bcftools, "query", "-f", QUERY_FORMAT, vcf],
                                check=True, capture_output=True, text=True)
    rows = [line.split("\t") for line in sample.stdout.splitlines()
            if line.startswith(name + "\t")][:100]
    if len(rows) < 20:
        return f"reference check: fewer than 20 sites on {name}"
    return rows


def _norm(name):
    if name.startswith("chr"):
        name = name[3:]
    return {"M": "MT"}.get(name, name)
