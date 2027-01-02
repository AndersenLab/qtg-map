"""Report preprints on the map that PubMed now links to a published paper.

    python -m qtg_map.preprints            # print what it finds
    python -m qtg_map.preprints --summary out.md

The map takes preprints, but a row should move to the journal version once there
is one. PubMed records an "UpdateIn" link on the preprint when that happens, so
this asks PubMed about every preprint row and reports the ones to update by hand.
Standard library only. It never changes a file in data/ and never fails the build.
"""
import argparse
import csv
import sys
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id="
# Journal names that mean the row cites a preprint.
PREPRINT_JOURNALS = {"biorxiv", "medrxiv", "arxiv", "research square", "ssrn", "preprints.org"}


def is_preprint(row):
    return row["journal"].strip().lower() in PREPRINT_JOURNALS


def preprint_rows(root=ROOT):
    """Every evidence row that cites a preprint, as (species, row)."""
    out = []
    for path in sorted(root.glob("data/*_evidence.csv")):
        species = path.name.split("_")[0]
        with open(path, encoding="utf-8", newline="") as f:
            out += [(species, r) for r in csv.DictReader(f) if is_preprint(r)]
    return out


def published_version(xml_text):
    """{preprint pmid: [{"pmid": ..., "source": ...}]} from PubMed's UpdateIn links."""
    found = {}
    for art in ET.fromstring(xml_text).iter("PubmedArticle"):
        cite = art.find("MedlineCitation")
        pmid = cite.findtext("PMID") if cite is not None else None
        if not pmid:
            continue
        for cc in art.iter("CommentsCorrections"):
            if cc.get("RefType") != "UpdateIn":
                continue
            found.setdefault(pmid, []).append(
                {"pmid": cc.findtext("PMID") or "", "source": (cc.findtext("RefSource") or "").strip()})
    return found


def ask_pubmed(pmids, timeout=60):
    if not pmids:
        return {}
    with urllib.request.urlopen(EFETCH + ",".join(sorted(set(pmids))), timeout=timeout) as r:
        return published_version(r.read().decode("utf-8"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", help="also write a markdown note to this file, only if something was found")
    args = ap.parse_args(argv)
    rows = preprint_rows()
    if not rows:
        print("No preprints on the map.")
        return 0
    print(f"{len(rows)} preprint row(s) on the map: " + ", ".join(sorted({f"{r['citation']} ({r['journal']})" for _, r in rows})))
    try:
        found = ask_pubmed([r["pmid"] for _, r in rows])
    except Exception as e:  # a lookup problem must never fail the monthly run
        print(f"Could not ask PubMed: {e}", file=sys.stderr)
        return 0
    lines = []
    for species, r in rows:
        for pub in found.get(r["pmid"], []):
            lines.append(f"- **{r['gene']}** ({species}): {r['citation']}, {r['journal']} is now published as "
                         f"{pub['source'] or 'a journal article'} (PMID {pub['pmid']}). "
                         f"Update the `{species}_evidence` tab: pmid, citation, journal, title, and doi.")
    if not lines:
        print("None of them has a published version in PubMed yet.")
        return 0
    note = "## Preprints to update\n\n" + "\n".join(dict.fromkeys(lines)) + "\n"
    print(note)
    if args.summary:
        Path(args.summary).write_text(note, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
