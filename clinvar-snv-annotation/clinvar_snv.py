#!/usr/bin/env python3
r"""
clinvar_snv.py - download SNV records from ClinVar (NCBI E-utilities).

For a given gene, disease and filters, saves one row per variant with:
ClinVar IDs (VariationID, VCV, AlleleID), rsID, gene, HGVS name, protein change,
molecular consequence, position and REF>ALT for GRCh37 and GRCh38, clinical
significance, review status, and associated conditions (with MedGen/OMIM IDs).
Only "single nucleotide variant" records are kept (filtered in the query and per record).

Usage:
  python3 clinvar_snv.py --gene BRCA1 --disease "breast cancer" \
      --significance pathogenic "likely pathogenic" --email you@example.com -o brca1.csv
  python3 clinvar_snv.py --gene FGFR3 NPR2 --per-condition -o panel.tsv

Multiple values in one option are combined with OR; different options with AND.
Output format follows the extension: .csv, .tsv or .json.
Requires Python 3.8+ and `requests`. NCBI asks for --email; --api-key raises
the rate limit from 3 to 10 requests/s.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
import xml.etree.ElementTree as ET
from typing import Iterable

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SNV_TYPE = "single nucleotide variant"
TOOL_NAME = "clinvar_snv_py"


# --------------------------------------------------------------------------- #
#  E-utilities client
# --------------------------------------------------------------------------- #
class EutilsClient:
    def __init__(self, email: str | None, api_key: str | None, retries: int = 4):
        self.session = requests.Session()
        self.email = email
        self.api_key = api_key
        self.retries = retries
        # NCBI limit: 3 requests/s without an API key, 10/s with one
        self.min_interval = 0.11 if api_key else 0.34
        self._last = 0.0

    def _params(self, extra: dict) -> dict:
        p = {"db": "clinvar", "tool": TOOL_NAME}
        if self.email:
            p["email"] = self.email
        if self.api_key:
            p["api_key"] = self.api_key
        p.update(extra)
        return p

    def _request(self, endpoint: str, params: dict) -> requests.Response:
        url = f"{EUTILS}/{endpoint}"
        for attempt in range(1, self.retries + 1):
            wait = self.min_interval - (time.time() - self._last)
            if wait > 0:
                time.sleep(wait)
            self._last = time.time()
            try:
                r = self.session.post(url, data=self._params(params), timeout=120)
                if r.status_code == 200:
                    return r
                if r.status_code in (429, 500, 502, 503, 504):
                    raise requests.HTTPError(f"HTTP {r.status_code}")
                r.raise_for_status()
            except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as e:
                if attempt == self.retries:
                    raise RuntimeError(f"{endpoint}: failed after {attempt} attempts ({e})")
                time.sleep(2 ** attempt)
        raise RuntimeError("unreachable")

    def esearch(self, term: str) -> tuple[int, str, str]:
        """Return (hit count, WebEnv, query_key)."""
        r = self._request("esearch.fcgi", {
            "term": term, "usehistory": "y", "retmax": 0, "retmode": "json",
        })
        res = r.json()["esearchresult"]
        if "ERROR" in res:
            raise RuntimeError(f"esearch error: {res['ERROR']}")
        warnings = res.get("warninglist", {})
        for key in ("phrasesignored", "quotedphrasesnotfound", "outputmessages"):
            for msg in warnings.get(key, []) or []:
                print(f"[NCBI warning] {key}: {msg}", file=sys.stderr)
        return int(res["count"]), res["webenv"], res["querykey"]

    def efetch_vcv(self, webenv: str, query_key: str, retstart: int, retmax: int) -> bytes:
        r = self._request("efetch.fcgi", {
            "WebEnv": webenv, "query_key": query_key,
            "retstart": retstart, "retmax": retmax,
            "rettype": "vcv", "is_variationid": "true", "retmode": "xml",
        })
        return r.content


# --------------------------------------------------------------------------- #
#  Query building
# --------------------------------------------------------------------------- #
def _q(value: str) -> str:
    value = value.strip().replace('"', "")
    return f'"{value}"'


def _or_group(values: Iterable[str], tag: str, prefix: str = "") -> str | None:
    parts = [f"{_q(prefix + v)}[{tag}]" for v in values if v and v.strip()]
    if not parts:
        return None
    return parts[0] if len(parts) == 1 else "(" + " OR ".join(parts) + ")"


def build_query(args: argparse.Namespace) -> str:
    clauses = [f'{_q(SNV_TYPE)}[Type of variation]']
    groups = [
        _or_group(args.gene or [], "gene"),
        _or_group(args.disease or [], "dis"),
        _or_group(args.significance or [], "Properties", prefix="clinsig "),
        _or_group(args.review_status or [], "revstat"),
        _or_group(args.molcons or [], "molcons"),
        _or_group(args.origin or [], "origin"),
        _or_group(args.chromosome or [], "chr"),
    ]
    clauses += [g for g in groups if g]
    if args.extra_query:
        clauses.append(f"({args.extra_query})")
    return " AND ".join(clauses)


# --------------------------------------------------------------------------- #
#  VCV XML parsing
# --------------------------------------------------------------------------- #
def _text(el: ET.Element | None) -> str:
    return (el.text or "").strip() if el is not None else ""


def _uniq(seq: Iterable[str]) -> list[str]:
    seen, out = set(), []
    for s in seq:
        if s and s not in seen:
            seen.add(s)
            out.append(s)
    return out


def _location(allele: ET.Element, assembly: str) -> dict:
    """SNV location for the given assembly (GRCh37 / GRCh38)."""
    for loc in allele.findall("./Location/SequenceLocation"):
        if loc.get("Assembly") != assembly:
            continue
        pos = loc.get("positionVCF") or loc.get("start") or ""
        return {
            "chr": loc.get("Chr", ""),
            "pos": pos,
            "ref": loc.get("referenceAlleleVCF", ""),
            "alt": loc.get("alternateAlleleVCF", ""),
            "accession": loc.get("Accession", ""),
        }
    return {"chr": "", "pos": "", "ref": "", "alt": "", "accession": ""}


def _condition_entries(rec: ET.Element) -> list[dict]:
    """Conditions from RCV records, each with its variant-condition classification."""
    out = []
    for rcv in rec.findall("./RCVList/RCVAccession"):
        cls = rcv.find("./RCVClassifications/GermlineClassification")
        rcv_sig = _text(cls.find("Description")) if cls is not None else ""
        rcv_rev = _text(cls.find("ReviewStatus")) if cls is not None else ""
        for cc in rcv.findall("./ClassifiedConditionList/ClassifiedCondition"):
            db, cid = cc.get("DB", ""), cc.get("ID", "")
            out.append({
                "name": _text(cc),
                "db_id": f"{db}:{cid}" if db and cid else "",
                "rcv": rcv.get("Accession", ""),
                "classification": rcv_sig,
                "review_status": rcv_rev,
            })
    return out


def parse_variation(va: ET.Element) -> dict | None:
    var_type = va.get("VariationType", "")
    if var_type.lower() != SNV_TYPE:
        return None  # second check: SNVs only
    rec = va.find("ClassifiedRecord")
    if rec is None:  # e.g. IncludedRecord - no own classification
        rec = va.find("IncludedRecord")
    if rec is None:
        return None
    allele = rec.find("SimpleAllele")
    if allele is None:
        return None

    genes = _uniq(g.get("Symbol", "") for g in allele.findall("./GeneList/Gene"))
    protein = _uniq(_text(p) for p in allele.findall("ProteinChange"))
    molcons = _uniq(
        mc.get("Type", "") for mc in allele.findall("./HGVSlist/HGVS/MolecularConsequence")
    )
    rsids = _uniq(
        "rs" + x.get("ID", "") for x in allele.findall("./XRefList/XRef")
        if x.get("DB") == "dbSNP" and x.get("ID")
    )

    germ = rec.find("./Classifications/GermlineClassification")
    g37, g38 = _location(allele, "GRCh37"), _location(allele, "GRCh38")
    conditions = _condition_entries(rec)

    return {
        "variation_id": va.get("VariationID", ""),
        "vcv_accession": f"{va.get('Accession', '')}.{va.get('Version', '')}".rstrip("."),
        "allele_id": allele.get("AlleleID", ""),
        "rsid": ";".join(rsids),
        "gene": ";".join(genes),
        "variation_name": va.get("VariationName", ""),
        "protein_change": ";".join(protein),
        "molecular_consequence": ";".join(molcons),
        "variation_type": var_type,
        "grch37_chr": g37["chr"], "grch37_pos": g37["pos"],
        "grch37_ref": g37["ref"], "grch37_alt": g37["alt"],
        "grch37_change": _change(g37),
        "grch38_chr": g38["chr"], "grch38_pos": g38["pos"],
        "grch38_ref": g38["ref"], "grch38_alt": g38["alt"],
        "grch38_change": _change(g38),
        "clinical_significance": _text(germ.find("Description")) if germ is not None else "",
        "review_status": _text(germ.find("ReviewStatus")) if germ is not None else "",
        "last_evaluated": (germ.get("DateLastEvaluated", "") if germ is not None else ""),
        "_conditions": conditions,
    }


def _change(loc: dict) -> str:
    """Format change as chr:pos:REF>ALT, e.g. 17:43045712:G>A"""
    if not (loc["chr"] and loc["pos"]):
        return ""
    return f"{loc['chr']}:{loc['pos']}:{loc['ref']}>{loc['alt']}"


def parse_vcv_xml(xml_bytes: bytes) -> list[dict]:
    root = ET.fromstring(xml_bytes)
    return [r for r in (parse_variation(va) for va in root.iter("VariationArchive")) if r]


# --------------------------------------------------------------------------- #
#  Output
# --------------------------------------------------------------------------- #
FIELDS = [
    "variation_id", "vcv_accession", "allele_id", "rsid", "gene",
    "variation_name", "protein_change", "molecular_consequence", "variation_type",
    "grch37_chr", "grch37_pos", "grch37_ref", "grch37_alt", "grch37_change",
    "grch38_chr", "grch38_pos", "grch38_ref", "grch38_alt", "grch38_change",
    "clinical_significance", "review_status", "last_evaluated",
]
CONDITION_FIELDS_JOINED = ["conditions", "condition_ids"]
CONDITION_FIELDS_SPLIT = [
    "condition", "condition_id", "rcv_accession",
    "condition_classification", "condition_review_status",
]


def flatten(records: list[dict], per_condition: bool, disease_filter: list[str]) -> list[dict]:
    rows = []
    needles = [d.lower() for d in disease_filter]
    for rec in records:
        base = {k: rec[k] for k in FIELDS}
        conds = rec["_conditions"]
        if per_condition:
            # keep only conditions matching --disease (if any match)
            if needles:
                matched = [c for c in conds if any(n in c["name"].lower() for n in needles)]
                conds = matched or conds
            for c in conds or [{"name": "", "db_id": "", "rcv": "",
                                "classification": "", "review_status": ""}]:
                rows.append({**base,
                             "condition": c["name"], "condition_id": c["db_id"],
                             "rcv_accession": c["rcv"],
                             "condition_classification": c["classification"],
                             "condition_review_status": c["review_status"]})
        else:
            rows.append({**base,
                         "conditions": " | ".join(_uniq(c["name"] for c in conds)),
                         "condition_ids": " | ".join(_uniq(c["db_id"] for c in conds))})
    return rows


def write_output(rows: list[dict], path: str, per_condition: bool) -> None:
    fields = FIELDS + (CONDITION_FIELDS_SPLIT if per_condition else CONDITION_FIELDS_JOINED)
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(rows, fh, ensure_ascii=False, indent=2)
        return
    delim = "\t" if ext in (".tsv", ".txt") else ","
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter=delim, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------- #
#  CLI
# --------------------------------------------------------------------------- #
def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Download ClinVar SNVs (GRCh37 + GRCh38) for a gene/disease/filters.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Usage:")[1] if "Usage:" in __doc__ else None,
    )
    f = p.add_argument_group("filters")
    f.add_argument("--gene", nargs="+", help="gene symbol(s), e.g. BRCA1 BRCA2")
    f.add_argument("--disease", nargs="+",
                   help='disease/phenotype, e.g. "breast cancer" (broad match, as in ClinVar)')
    f.add_argument("--significance", nargs="+",
                   help='clinical significance, e.g. pathogenic "likely pathogenic" '
                        '"uncertain significance" benign "conflicting classifications of pathogenicity"')
    f.add_argument("--review-status", nargs="+",
                   help='review status, e.g. "reviewed by expert panel" '
                        '"criteria provided, multiple submitters, no conflicts"')
    f.add_argument("--molcons", nargs="+",
                   help="molecular consequence, e.g. missense nonsense \"splice donor\" synonymous")
    f.add_argument("--origin", nargs="+", help="origin: germline, somatic, \"de novo\" ...")
    f.add_argument("--chromosome", nargs="+", help="chromosome, e.g. 17 X")
    f.add_argument("--extra-query", help="any extra Entrez query fragment (joined with AND)")

    o = p.add_argument_group("output")
    o.add_argument("-o", "--output", default="clinvar_snv.csv",
                   help="output file: .csv, .tsv or .json (default: clinvar_snv.csv)")
    o.add_argument("--per-condition", action="store_true",
                   help="one row per variant-condition pair (with RCV and classification)")
    o.add_argument("--max", type=int, default=0, help="max number of records (0 = all)")
    o.add_argument("--batch", type=int, default=100, help="records per efetch request (default: 100)")
    o.add_argument("--show-query", action="store_true", help="only print the query and hit count")

    n = p.add_argument_group("NCBI")
    n.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                   help="e-mail for NCBI (or NCBI_EMAIL env variable)")
    n.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                   help="NCBI API key (or NCBI_API_KEY env variable)")

    args = p.parse_args(argv)
    if not (args.gene or args.disease or args.extra_query or args.chromosome):
        p.error("give at least one of --gene, --disease, --chromosome or --extra-query")
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    client = EutilsClient(args.email, args.api_key)

    query = build_query(args)
    print(f"Query: {query}", file=sys.stderr)
    count, webenv, qkey = client.esearch(query)
    print(f"Found in ClinVar: {count} SNVs", file=sys.stderr)
    if args.show_query or count == 0:
        return 0

    total = min(count, args.max) if args.max else count
    records: list[dict] = []
    for start in range(0, total, args.batch):
        size = min(args.batch, total - start)
        xml_bytes = client.efetch_vcv(webenv, qkey, start, size)
        try:
            batch = parse_vcv_xml(xml_bytes)
        except ET.ParseError as e:
            print(f"[error] could not parse batch starting at {start}: {e}", file=sys.stderr)
            continue
        records.extend(batch)
        print(f"  fetched {min(start + size, total)}/{total} (SNVs in batch: {len(batch)})",
              file=sys.stderr)

    rows = flatten(records, args.per_condition, args.disease or [])
    write_output(rows, args.output, args.per_condition)
    print(f"Saved {len(rows)} rows ({len(records)} variants) to {args.output}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())