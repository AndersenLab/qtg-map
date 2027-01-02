"""Read the curated tables, validate them, and write qtg_map/qtg.json.

    python -m qtg_map.sync                        # use the committed snapshot in data/*.csv
    python -m qtg_map.sync --pull                 # download the Google Sheet first
    python -m qtg_map.sync --species briggsae     # one species only

Any validation error stops the run before a file is changed, so a typo in the
Sheet cannot reach the website. Standard library only.
"""
import argparse
import csv
import gzip
import io
import json
import os
import re
import sys
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SHEET_ID = os.environ.get("QTG_SHEET_ID", "1vsYSvpI012brj0hOYP_8pj5bKcRpwkCOQv1jzshNCHI")
SHEET_GID = {"elegans_genes": "1001", "elegans_evidence": "1145953043",
             "briggsae_genes": "2001", "briggsae_evidence": "2002",
             "tropicalis_genes": "3001", "tropicalis_evidence": "3002"}

# Nuclear chromosome lengths (bp) of each species' CaeNDR reference genome.
SPECIES = {
    "elegans": {"name": "C. elegans", "assembly": "WBcel235", "strain": "N2", "annotation": "wbcel235_ensembl116_genes.tsv.gz",
                "chroms": {"I": 15072434, "II": 15279421, "III": 13783801, "IV": 17493829, "V": 20924180, "X": 17718942}},
    "briggsae": {"name": "C. briggsae", "assembly": "QX1410", "strain": "QX1410", "annotation": None,
                 "chroms": {"I": 15540809, "II": 16595099, "III": 14810976, "IV": 17080301, "V": 19933398, "X": 22220885}},
    "tropicalis": {"name": "C. tropicalis", "assembly": "NIC58", "strain": "NIC58", "annotation": None,
                   "chroms": {"I": 12301352, "II": 12746191, "III": 11893256, "IV": 13967141, "V": 15342032, "X": 15972007}},
}
METHODS = ("association", "linkage", "BSA", "candidate")
GENE_COLUMNS = "gene wbgene_id chrom start end paralogues notes aliases".split()
EVIDENCE_COLUMNS = ("gene pmid citation journal title doi phenotype mapping_method experimental_design strains "
                    "qtv allele_origin allele_frequency pleiotropy include source notes").split()
COLUMNS = {f"{s}_{t}": (GENE_COLUMNS if t == "genes" else EVIDENCE_COLUMNS) for s in SPECIES for t in ("genes", "evidence")}


class SheetError(Exception):
    pass


def parse(text, tab):
    """CSV text to a list of dicts, every value a stripped string."""
    if re.match(r"\s*<(!doctype|html)", text, re.I):
        raise SheetError("The Sheet is not readable by link. Share it as 'Anyone with the link: Viewer'.")
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")))
    missing = [c for c in COLUMNS[tab] if c not in (reader.fieldnames or [])]
    if missing:
        raise SheetError(f"{tab} tab: missing column(s) {', '.join(missing)}")
    rows = [{c: " ".join((r[c] or "").split()) for c in COLUMNS[tab]} for r in reader]
    # A checkbox column leaves FALSE in otherwise empty rows.
    return [r for r in rows if any(v for c, v in r.items() if c != "include")]


def pull(tab):
    gid = SHEET_GID.get(tab)
    if gid is None:
        raise SheetError(f"{tab} tab: no sheet gid is configured, so --pull cannot read it")
    url = f"https://docs.google.com/spreadsheets/d/{SHEET_ID}/export?format=csv&gid={gid}"
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.read().decode("utf-8")


def read_annotation(species="elegans"):
    name = SPECIES[species]["annotation"]
    if not name:
        return {}, {}
    path = ROOT / "data/reference" / name
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {r["wbgene_id"]: r for r in rows}, {r["symbol"]: r for r in rows if r["symbol"]}


def fill(genes, by_id, by_symbol):
    """Fill blank IDs and positions from the annotation, so a new gene needs only its name."""
    for g in genes:
        ref = by_id.get(g["wbgene_id"]) if g["wbgene_id"] else by_symbol.get(g["gene"])
        for c in ("wbgene_id", "chrom", "start", "end"):
            if not g[c] and ref:
                g[c] = ref[c]


def as_int(x):
    return int(x) if re.fullmatch(r"\d+", x) else None


def split(x):
    return [v.strip() for v in x.split(";") if v.strip()]


def validate(genes, evidence, by_id, species="elegans"):
    CHROMS = SPECIES[species]["chroms"]
    err = []
    names = Counter(g["gene"] for g in genes)
    for g in genes:
        s, e, who = as_int(g["start"]), as_int(g["end"]), g["gene"] or "(blank gene)"
        if names[g["gene"]] > 1:
            err.append(f"genes: {who} is listed twice")
        if not g["gene"]:
            err.append("genes: a row has no gene name")
        if g["chrom"] not in CHROMS:
            err.append(f"genes: {who} has no usable chromosome (I, II, III, IV, V, X), and none was found in the annotation")
        elif s is None or e is None:
            err.append(f"genes: {who} has no usable position, and none was found in the annotation")
        elif not 1 <= s <= e <= CHROMS[g["chrom"]]:
            err.append(f"genes: {who} is off the chromosome, or its start is after its end")
        if g["wbgene_id"] and by_id:
            ref = by_id.get(g["wbgene_id"])
            if not ref:
                err.append(f"genes: {who} has a gene ID that is not in the annotation ({g['wbgene_id']})")
                continue
            # A new gene name can still be a sequence name, such as C08B6.3, in the annotation.
            if re.fullmatch(r"[a-z]{3,4}-\d+\S*", ref["symbol"]) and ref["symbol"] != g["gene"]:
                err.append(f"genes: {who} does not match {g['wbgene_id']}, which is {ref['symbol']}")
            # Catches a slipped digit, such as 11.75 Mb typed for 1.175 Mb.
            if (g["chrom"], g["start"], g["end"]) != (ref["chrom"], ref["start"], ref["end"]):
                err.append(f"genes: {who} is at {g['chrom']}:{g['start']}-{g['end']}, but the annotation has "
                           f"{ref['chrom']}:{ref['start']}-{ref['end']}")
    pairs = Counter((r["gene"], r["pmid"]) for r in evidence)
    for r in evidence:
        who = f"{r['gene'] or '(blank gene)'} / PMID {r['pmid'] or '(blank)'}"
        if pairs[(r["gene"], r["pmid"])] > 1:
            err.append(f"evidence: {who} is listed twice")
        if r["gene"] not in names:
            err.append(f"evidence: {who} has a gene that is not in the genes tab")
        if as_int(r["pmid"]) is None:
            err.append(f"evidence: {who} has a PMID that is not a number")
        if not re.fullmatch(r"10\.\d{4,9}/\S+", r["doi"]):
            err.append(f"evidence: {who} has a missing or malformed DOI")
        m = split(r["mapping_method"])
        if not m or any(v not in METHODS for v in m):
            err.append(f"evidence: {who} needs a mapping_method of association, linkage, BSA, or candidate")
        if r["allele_origin"] not in ("natural", "laboratory"):
            err.append(f"evidence: {who} needs an allele_origin of natural or laboratory")
        if r["include"].upper() not in ("TRUE", "FALSE"):
            err.append(f"evidence: {who} needs include set to TRUE or FALSE")
        if not (r["phenotype"] and r["citation"]):
            err.append(f"evidence: {who} is missing a phenotype or citation")
    cited = {r["gene"] for r in evidence}
    err += [f"genes: {g} has no paper in the evidence tab" for g in names if g and g not in cited]
    return list(dict.fromkeys(err))


def to_json(genes, evidence, species="elegans"):
    CHROMS = SPECIES[species]["chroms"]
    papers = {}
    for r in sorted(evidence, key=lambda r: -int(r["pmid"])):
        if r["include"].upper() != "TRUE":
            continue
        papers.setdefault(r["gene"], []).append({
            **{k: r[k] or None for k in ("pmid", "doi", "citation", "journal", "title", "phenotype")},
            "methods": split(r["mapping_method"]), "design": r["experimental_design"] or None,
            "strains": r["strains"] or None, "qtv": r["qtv"] or None,
            "origin": r["allele_origin"], "frequency": r["allele_frequency"] or None,
        })
    order = list(CHROMS)
    shown = sorted((g for g in genes if g["gene"] in papers), key=lambda g: (order.index(g["chrom"]), int(g["start"])))
    return {
        "species": SPECIES[species]["name"],
        "order": list(SPECIES).index(species),
        "assembly": SPECIES[species]["assembly"],
        "chromosomes": [{"chrom": c, "length": n} for c, n in CHROMS.items()],
        "genes": [{"gene": g["gene"], "wbgene_id": g["wbgene_id"] or None, "chrom": g["chrom"],
                   "start": int(g["start"]), "end": int(g["end"]), "aliases": split(g["aliases"]), "papers": papers[g["gene"]]} for g in shown],
    }


def write_csv(path, tab, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, COLUMNS[tab], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pull", action="store_true", help="download the Google Sheet first")
    ap.add_argument("--species", choices=list(SPECIES), action="append", help="only this species (repeatable)")
    args = ap.parse_args(argv)
    wanted = args.species or list(SPECIES)
    tabs = [f"{s}_{t}" for s in wanted for t in ("genes", "evidence")]
    try:
        tables = {t: parse(pull(t) if args.pull else (ROOT / f"data/{t}.csv").read_text(encoding="utf-8"), t) for t in tabs}
    except (SheetError, OSError) as e:
        print(f"Could not read the tables: {e}", file=sys.stderr)
        return 1
    err, out = [], {}
    for s in wanted:
        genes, evidence = tables[f"{s}_genes"], tables[f"{s}_evidence"]
        by_id, by_symbol = read_annotation(s)
        fill(genes, by_id, by_symbol)
        found = validate(genes, evidence, by_id, s)
        err += [f"{s}: {e}" for e in found]
        out[s] = (genes, evidence)
    if err:
        print("Validation failed. Nothing was written.\n- " + "\n- ".join(err), file=sys.stderr)
        return 1
    data = json.loads((ROOT / "qtg_map/qtg.json").read_text(encoding="utf-8")) if (ROOT / "qtg_map/qtg.json").exists() else {}
    for s, (genes, evidence) in out.items():
        write_csv(ROOT / f"data/{s}_genes.csv", f"{s}_genes", genes)
        write_csv(ROOT / f"data/{s}_evidence.csv", f"{s}_evidence", evidence)
        data[s] = to_json(genes, evidence, s)
    data = {s: data[s] for s in SPECIES if s in data}
    (ROOT / "qtg_map/qtg.json").write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for s, d in data.items():
        print(f"{SPECIES[s]['name']}: {len(d['genes'])} genes and {sum(len(g['papers']) for g in d['genes'])} gene-paper records")
    return 0


if __name__ == "__main__":
    sys.exit(main())
