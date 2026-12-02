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
        if length is None:
            return f"reference check: SNP contig {chrom} has no length in {vcf}"
        if hit is None or hit[1] != length:
            bad.append(f"{chrom}:{length} vs BAM {hit}")
        elif cfg.get("input_mode") == "bam" and key in AUTOSOMES and hit[0] != chrom:
            return f"BAM and SNP VCF contig names must match: {hit[0]} / {chrom}"
        if len(bad) >= 3:
            break
    if bad:
        return "reference check: SNP contig lengths differ from BAM: " + "; ".join(bad)

    autosomes = []
    for number in range(1, 23):
        matches = [name for name in vcf_sq if _norm(name) == str(number)]
        if len(matches) != 1:
            return f"reference check: expected one chr{number} contig in {vcf}"
        autosomes.append((matches[0], f"chr{number}"))
    indexed = any(os.path.isfile(vcf + suffix) for suffix in (".csi", ".tbi"))
    try:
        unindexed_sites = {} if indexed else _sample_unindexed(bcf, vcf, [name for name, _ in autosomes])
    except subprocess.CalledProcessError as exc:
        return f"reference check: cannot read {vcf} ({exc})"
    for name, panel_name in autosomes:
        src = os.path.join(panel, f"{panel_name}.genotypes.bcf")
        if not os.path.exists(src):
            return f"reference check: Eagle panel missing {src}"
        try:
            panel_sq = _contig_lengths(bcf, src)
            if panel_name not in panel_sq:
                return f"reference check: Eagle panel {src} lacks contig {panel_name}"
            # The distributed 1000G Eagle BCF declares its contig without a length.
            if panel_sq[panel_name] is not None and panel_sq[panel_name] != vcf_sq[name]:
                return f"reference check: {name} length {vcf_sq[name]} != panel {panel_sq[panel_name]}"
            rows = _sample_indexed(bcf, vcf, name) if indexed else unindexed_sites[name]
            if len(rows) < 20:
                return f"reference check: fewer than 20 sites on {name}"
            region = f"{panel_name}:{rows[0][1]}-{rows[-1][1]}"
            panel_rows = subprocess.run(
                [bcf, "query", "-r", region, "-f", QUERY_FORMAT, src],
                check=True, capture_output=True, text=True).stdout.splitlines()
        except subprocess.CalledProcessError as exc:
            return f"reference check: cannot compare {name} in {vcf} and {src} ({exc})"
        panel_set = {tuple(row.split("\t")[1:]) for row in panel_rows}
        missing = [row for row in rows if tuple(row[1:]) not in panel_set]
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
        out[fields["ID"]] = int(fields["length"]) if "length" in fields else None
    return out


def _sample_indexed(bcftools, vcf, name):
    command = [bcftools, "query", "-r", f"{name}:1-5000000", "-f", QUERY_FORMAT, vcf]
    sample = subprocess.run(command, check=True, capture_output=True, text=True)
    if not sample.stdout:
        command[3] = name
        sample = subprocess.run(command, check=True, capture_output=True, text=True)
    return [line.split("\t") for line in sample.stdout.splitlines()[:100]]


def _sample_unindexed(bcftools, vcf, names):
    # Scan an unindexed VCF once and retain up to 100 sites per chromosome.
    rows = {name: [] for name in names}
    command = [bcftools, "query", "-f", QUERY_FORMAT, vcf]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as sample:
        for line in sample.stdout:
            fields = line.rstrip("\n").split("\t")
            saved = rows.get(fields[0])
            if saved is not None and len(saved) < 100:
                saved.append(fields)
        status = sample.wait()
    if status:
        raise subprocess.CalledProcessError(status, command)
    return {
        name: [site for site in sites if int(site[1]) <= 5_000_000] or sites
        for name, sites in rows.items()
    }


def _norm(name):
    if name.startswith("chr"):
        name = name[3:]
    return {"M": "MT"}.get(name, name)
