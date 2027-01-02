import copy
import csv
from pathlib import Path

import pytest

from app import app
from qtg_map import load_data, preprints, sync

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture
def tables():
    by_id, by_symbol = sync.read_annotation()
    t = {k: sync.parse((ROOT / f"data/{k}.csv").read_text(encoding="utf-8"), k) for k in sync.COLUMNS}
    return t["elegans_genes"], t["elegans_evidence"], by_id, by_symbol


@pytest.fixture
def every():
    """Every species: (key, genes, evidence, by_id)."""
    out = []
    for s in sync.SPECIES:
        by_id, by_symbol = sync.read_annotation(s)
        g = sync.parse((ROOT / f"data/{s}_genes.csv").read_text(encoding="utf-8"), f"{s}_genes")
        e = sync.parse((ROOT / f"data/{s}_evidence.csv").read_text(encoding="utf-8"), f"{s}_evidence")
        sync.fill(g, by_id, by_symbol)
        out.append((s, g, e, by_id))
    return out


def test_every_species_validates(every):
    for s, g, e, by_id in every:
        assert sync.validate(g, e, by_id, s) == [], s


def test_every_gene_is_on_its_reference(every):
    for s, g, e, by_id in every:
        chroms = sync.SPECIES[s]["chroms"]
        assert len(chroms) == 6
        for row in g:
            assert 1 <= int(row["start"]) <= int(row["end"]) <= chroms[row["chrom"]], (s, row["gene"])


def test_species_are_kept_apart(every):
    data = load_data()
    assert list(data) == list(sync.SPECIES)
    for s, g, e, by_id in every:
        assert data[s]["assembly"] == sync.SPECIES[s]["assembly"]
        assert {x["gene"] for x in data[s]["genes"]} <= {x["gene"] for x in g}
    assert data["briggsae"]["genes"] != data["tropicalis"]["genes"]


def row(rows, gene):
    return next(r for r in rows if r["gene"] == gene)


def test_seed_matches_the_review(tables):
    genes, evidence, by_id, _ = tables
    review = [r for r in evidence if r["source"].startswith("Evans et al. (2021)")]
    assert len({r["gene"] for r in review}) == 37
    assert len({r["gene"] for r in review if r["qtv"]}) == 24
    assert sync.validate(genes, evidence, by_id) == []


def test_committed_json_is_current(every):
    assert {s: sync.to_json(g, e, s) for s, g, e, _ in every} == load_data()


def test_new_gene_needs_only_a_name(tables):
    *_, by_id, by_symbol = tables
    g = dict.fromkeys(sync.GENE_COLUMNS, "") | {"gene": "unc-119"}
    sync.fill([g], by_id, by_symbol)
    assert g["chrom"] == "III" and g["wbgene_id"].startswith("WBGene")


@pytest.mark.parametrize("tab,gene,change,message", [
    ("elegans_genes", "eak-3", {"start": "11750740", "end": "11765580"}, "annotation has III:1175074"),
    ("elegans_genes", "ben-1", {"wbgene_id": "WBGene00003807"}, "which is npr-1"),
    ("elegans_genes", "ben-1", {"chrom": "Y"}, "no usable chromosome"),
    ("elegans_genes", "piRNA", {"end": "99999999"}, "off the chromosome"),
    ("elegans_evidence", "ben-1", {"doi": "https://doi.org/10.1/x"}, "malformed DOI"),
    ("elegans_evidence", "ben-1", {"mapping_method": "GWAS"}, "mapping_method"),
    ("elegans_evidence", "ben-1", {"gene": "ben-2"}, "not in the genes tab"),
    ("elegans_evidence", "ben-1", {"include": ""}, "include"),
])
def test_typos_are_caught(tables, tab, gene, change, message):
    genes, evidence, by_id, _ = copy.deepcopy(tables[:2]) + tables[2:]
    row({"elegans_genes": genes, "elegans_evidence": evidence}[tab], gene).update(change)
    assert any(message in e for e in sync.validate(genes, evidence, by_id))


def test_failed_run_leaves_files_alone(tmp_path, monkeypatch):
    for d in ("data/reference", "qtg_map"):
        (tmp_path / d).mkdir(parents=True)
    for f in [f"data/{s}_{t}.csv" for s in sync.SPECIES for t in ("genes", "evidence")] + ["data/reference/wbcel235_ensembl116_genes.tsv.gz"]:
        (tmp_path / f).write_bytes((ROOT / f).read_bytes())
    p = tmp_path / "data/elegans_genes.csv"
    p.write_text(p.read_text().replace(",1175074,", ",11750740,"))
    before = p.read_text()
    monkeypatch.setattr(sync, "ROOT", tmp_path)
    assert sync.main([]) == 1
    assert p.read_text() == before and not (tmp_path / "qtg_map/qtg.json").exists()


def test_new_name_for_a_sequence_name_is_allowed(tables):
    genes, evidence, by_id, _ = tables
    assert by_id[row(genes, "gtnt-1")["wbgene_id"]]["symbol"] == "C08B6.3"
    assert sync.validate(genes, evidence, by_id) == []


def test_private_sheet_and_checkbox_rows():
    with pytest.raises(sync.SheetError, match="not readable by link"):
        sync.parse("<!DOCTYPE html><html>", "genes")
    head = ",".join(sync.EVIDENCE_COLUMNS)
    blank = ",".join("FALSE" if c == "include" else "" for c in sync.EVIDENCE_COLUMNS)
    assert sync.parse(f"{head}\n{blank}\n", "elegans_evidence") == []


def test_routes():
    c = app.test_client()
    assert b"QtgMap.render" in c.get("/tools/qtg-map/").data
    assert b"<h1>" not in c.get("/tools/qtg-map/embed").data
    assert len(c.get("/tools/qtg-map/data.json").json["elegans"]["genes"]) == len(load_data()["elegans"]["genes"])
    assert c.get("/tools/qtg-map/static/qtg-map.js").status_code == 200


PUBMED_XML = """<?xml version="1.0"?>
<PubmedArticleSet>
 <PubmedArticle><MedlineCitation><PMID Version="1">42990224</PMID>
  <CommentsCorrectionsList>
   <CommentsCorrections RefType="UpdateIn">
    <RefSource>Nat Ecol Evol. 2027 Mar;11(3):400-412</RefSource><PMID Version="1">43999001</PMID>
   </CommentsCorrections>
  </CommentsCorrectionsList></MedlineCitation></PubmedArticle>
 <PubmedArticle><MedlineCitation><PMID Version="1">42000001</PMID>
  <CommentsCorrectionsList>
   <CommentsCorrections RefType="CommentIn"><RefSource>Some commentary</RefSource><PMID>1</PMID></CommentsCorrections>
  </CommentsCorrectionsList></MedlineCitation></PubmedArticle>
</PubmedArticleSet>"""


def test_published_preprints_are_spotted():
    found = preprints.published_version(PUBMED_XML)
    assert found["42990224"] == [{"pmid": "43999001", "source": "Nat Ecol Evol. 2027 Mar;11(3):400-412"}]
    assert "42000001" not in found, "only UpdateIn counts, not other notices"
    assert preprints.published_version("<PubmedArticleSet/>") == {}


def test_preprint_rows_are_found_in_every_species():
    rows = preprints.preprint_rows()
    assert all(preprints.is_preprint(r) for _, r in rows)
    assert {s for s, _ in rows} <= set(sync.SPECIES)
    journals = {r["journal"] for _, r in rows}
    assert all(j.lower() in preprints.PREPRINT_JOURNALS for j in journals)


def test_a_published_row_is_not_called_a_preprint():
    assert not preprints.is_preprint({"journal": "Nature"})
    assert preprints.is_preprint({"journal": "bioRxiv"}) and preprints.is_preprint({"journal": "  medRxiv "})
