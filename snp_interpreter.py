#!/usr/bin/env python3
"""
snp_interpreter.py - find ALT genotypes in VCF files that match ClinVar variants.

Reports sample genotypes carrying an ALT allele (not 0/0) whose chr + pos + REF + ALT
match a variant in the ClinVar table produced by clinvar_snv.py (grch37_* or grch38_* columns).

Output: TSV, one row per sample x allele x ClinVar variant, with genotype, depth,
conditions, clinical significance, gene, ClinVar variation_id and VCV accession.
  match = exact          sample allele matches ClinVar REF/ALT
  match = position_only  (--include-position-only) same position, different ALT;
                         ClinVar alleles shown in clinvar_alleles

Usage:
  python3 snp_interpreter.py --clinvar snp_list.csv GT_sample.vcf
  python3 snp_interpreter.py --clinvar snp_list.csv --build 38 -o results/ *.vcf.gz

Genome build is auto-detected from the file name or VCF header; override with --build 37|38.
Python 3.8+, standard library only. Accepts .vcf and .vcf.gz.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import sys
from collections import defaultdict

OUT_FIELDS = [
    "sample", "chr", "pos", "ref", "alt", "genotype", "depth", "match",
    "conditions", "condition_ids", "clinical_significance", "review_status",
    "gene", "variation_name", "variation_id", "vcv_accession", "clinvar_alleles",
]
MISSING_ALT = {".", "*", "<*>", "<NON_REF>", "<X>"}


def norm_chr(c: str) -> str:
    c = c.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return "MT" if c.upper() in ("M", "MT") else c.upper() if c.upper() in ("X", "Y") else c


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else \
        open(path, encoding="utf-8")


# --------------------------------------------------------------------------- #
#  ClinVar
# --------------------------------------------------------------------------- #
def load_clinvar(path: str, build: str):
    """Zwraca: exact[(chr,pos,ref,alt)] -> [wiersze], by_pos[(chr,pos)] -> [wiersze]."""
    exact, by_pos = defaultdict(list), defaultdict(list)
    p = f"grch{build}_"
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t" if path.endswith((".tsv", ".txt")) else ",")
        need = [p + "chr", p + "pos", p + "ref", p + "alt", "variation_id"]
        missing = [c for c in need if c not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"Plik ClinVar nie ma kolumn: {', '.join(missing)}")
        for row in reader:
            if not row[p + "pos"]:
                continue
            ch, pos = norm_chr(row[p + "chr"]), row[p + "pos"].strip()
            ref, alt = row[p + "ref"].upper(), row[p + "alt"].upper()
            exact[(ch, pos, ref, alt)].append(row)
            by_pos[(ch, pos)].append(row)
    return exact, by_pos


# --------------------------------------------------------------------------- #
#  VCF
# --------------------------------------------------------------------------- #
def detect_build(path: str, header_lines: list[str]) -> str | None:
    text = os.path.basename(path) + "\n" + "\n".join(
        h for h in header_lines if h.startswith(("##reference", "##bcftools", "##GATK", "##contig=<ID=1,")))
    if re.search(r"GRCh38|hg38|GCA_000001405\.15|length=248956422", text, re.I):
        return "38"
    if re.search(r"GRCh37|hg19|hs37d5|b37|human_g1k_v37|length=249250621", text, re.I):
        return "37"
    return None


def read_vcf(path: str):
    """Generator: (header_lines, samples) jako pierwszy element, potem rekordy (lista pól)."""
    header, samples = [], []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##"):
                header.append(line)
            elif line.startswith("#CHROM"):
                # nazwa próbki bez ścieżki i rozszerzenia (np. ../x.bam -> x)
                samples = [re.sub(r"\.(bam|cram|sam)$", "", os.path.basename(s))
                           for s in line.split("\t")[9:]]
                yield header, samples
            elif line.strip():
                yield line.split("\t")


def sample_alt_alleles(gt: str, alts: list[str]) -> list[str]:
    """Allele ALT obecne w genotypie (np. 0/1 -> [alts[0]], 1/2 -> [alts[0], alts[1]])."""
    out = []
    for a in re.split(r"[/|]", gt):
        if a.isdigit() and int(a) > 0 and int(a) <= len(alts):
            allele = alts[int(a) - 1].upper()
            if allele not in MISSING_ALT and allele not in out:
                out.append(allele)
    return out


def info_dp(info: str) -> str:
    m = re.search(r"(?:^|;)DP=(\d+)", info)
    return m.group(1) if m else ""


def process_vcf(path, clinvar_path, build_arg, include_pos_only, cache):
    stream = read_vcf(path)
    try:
        header, samples = next(stream)
    except StopIteration:
        print(f"[{path}] brak linii #CHROM - pomijam", file=sys.stderr)
        return [], {}
    build = build_arg or detect_build(path, header)
    if not build:
        sys.exit(f"[{path}] nie rozpoznano buildu - podaj --build 37 lub --build 38")
    if build not in cache:
        cache[build] = load_clinvar(clinvar_path, build)
    exact, by_pos = cache[build]

    rows = []
    stats = {"build": build, "records": 0, "nonref": 0, "exact": 0, "pos_only": 0}
    for f in stream:
        if len(f) < 10:
            continue
        stats["records"] += 1
        ch, pos, ref, alts = norm_chr(f[0]), f[1], f[3].upper(), f[4].split(",")
        fmt = f[8].split(":")
        for si, sname in enumerate(samples):
            vals = dict(zip(fmt, f[9 + si].split(":")))
            gt = vals.get("GT", "")
            called = sample_alt_alleles(gt, alts)
            if not called:
                continue
            stats["nonref"] += 1
            dp = vals.get("DP") or info_dp(f[7])
            for alt in called:
                hits = exact.get((ch, pos, ref, alt))
                if hits:
                    stats["exact"] += 1
                    rows += [make_row(sname, ch, pos, ref, alt, gt, dp, "exact", h) for h in hits]
                elif include_pos_only and (ch, pos) in by_pos:
                    stats["pos_only"] += 1
                    cv = by_pos[(ch, pos)]
                    alleles = ",".join(sorted({f"{r[f'grch{build}_ref']}>{r[f'grch{build}_alt']}" for r in cv}))
                    rows += [make_row(sname, ch, pos, ref, alt, gt, dp, "position_only", h, alleles)
                             for h in cv]
    return rows, stats


def make_row(sample, ch, pos, ref, alt, gt, dp, match, cv, clinvar_alleles=""):
    return {
        "sample": sample, "chr": ch, "pos": pos, "ref": ref, "alt": alt,
        "genotype": gt, "depth": dp, "match": match,
        "conditions": cv.get("conditions") or cv.get("condition", ""),
        "condition_ids": cv.get("condition_ids") or cv.get("condition_id", ""),
        "clinical_significance": cv.get("clinical_significance", ""),
        "review_status": cv.get("review_status", ""),
        "gene": cv.get("gene", ""), "variation_name": cv.get("variation_name", ""),
        "variation_id": cv.get("variation_id", ""), "vcv_accession": cv.get("vcv_accession", ""),
        "clinvar_alleles": clinvar_alleles,
    }


def chr_key(c: str):
    return (0, int(c), "") if c.isdigit() else (1, 0, c)


# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Dopasowuje warianty alternatywne z VCF do rekordów ClinVar.")
    ap.add_argument("vcf", nargs="+", help="plik(i) VCF (.vcf lub .vcf.gz)")
    ap.add_argument("--clinvar", required=True, help="plik CSV/TSV z clinvar_snv.py")
    ap.add_argument("--build", choices=["37", "38"], help="wymuś build (domyślnie wykrywany)")
    ap.add_argument("-o", "--output",
                    help="plik wynikowy (dla jednego VCF) albo katalog (dla wielu). "
                         "Domyślnie <nazwa_vcf>_clinvar_hits.tsv obok pliku VCF")
    ap.add_argument("--include-position-only", action="store_true",
                    help="dopisz też pozycje, gdzie próbka ma inny ALT niż ten w ClinVar")
    args = ap.parse_args(argv)

    out_is_dir = args.output and (len(args.vcf) > 1 or os.path.isdir(args.output)
                                  or args.output.endswith("/"))
    if out_is_dir:
        os.makedirs(args.output, exist_ok=True)

    cache = {}
    for vcf in args.vcf:
        rows, st = process_vcf(vcf, args.clinvar, args.build, args.include_position_only, cache)
        base = re.sub(r"\.vcf(\.gz)?$", "", os.path.basename(vcf))
        if out_is_dir:
            out = os.path.join(args.output, f"{base}_clinvar_hits.tsv")
        elif args.output:
            out = args.output
        else:
            out = os.path.join(os.path.dirname(vcf) or ".", f"{base}_clinvar_hits.tsv")

        rows.sort(key=lambda r: (r["sample"], chr_key(r["chr"]), int(r["pos"]), r["alt"]))
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=OUT_FIELDS, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

        if st:
            msg = (f"[{os.path.basename(vcf)}] GRCh{st['build']}: {st['records']} pozycji, "
                   f"{st['nonref']} genotypów z allelem ALT, {st['exact']} zgodnych z ClinVar")
            if args.include_position_only:
                msg += f", {st['pos_only']} tylko po pozycji"
            print(msg + f" -> {out}", file=sys.stderr)
            if st["nonref"] == 0:
                print("    (brak wariantów alternatywnych - wszystkie genotypy 0/0 lub brak wywołania)",
                      file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())