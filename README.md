# CaeNDR QTG map

An interactive version of Figure 1 from [Evans *et al.* (2021)](https://doi.org/10.1016/j.tig.2021.06.005): validated quantitative trait genes (QTGs) on the chromosomes of three *Caenorhabditis* species, one tab each. Hover for details, click to open the paper.

| Species | Reference | Genes |
|---|---|---|
| *C. elegans* | WBcel235 (N2) | the review's 37, plus later additions |
| *C. briggsae* | QX1410 | from a PubMed search |
| *C. tropicalis* | NIC58 | from a PubMed search |

Each tab has its own link: add `#elegans`, `#briggsae` or `#tropicalis` to the address.

The data live in a [Google Sheet](https://docs.google.com/spreadsheets/d/1vsYSvpI012brj0hOYP_8pj5bKcRpwkCOQv1jzshNCHI/edit), one pair of tabs per species. The site never reads the Sheet directly. A sync step checks it and writes `qtg_map/qtg.json`, so a typo in the Sheet cannot break the page.

In *C. briggsae* and *C. tropicalis*, several causal genes sit in hyperdivergent haplotypes that are absent from the reference genome. Those rows carry the homologous locus instead, and say so in their notes, so the band marks a region rather than a gene.

## Run it

```sh
pip install -r requirements.txt
python app.py                            # http://127.0.0.1:5000
python app.py --build dist/index.html    # one self-contained HTML file
python -m pytest
```

## Update the data

1. Edit the Sheet, in that species' pair of tabs. A new paper for a known gene is one row in `<species>_evidence`. A new gene also needs one row in `<species>_genes`. For *C. elegans* the name alone is enough, because the sync fills in the ID and position from the annotation; for a name too new for the annotation, also give the WBGene ID. *C. briggsae* and *C. tropicalis* have no annotation file yet, so give `chrom`, `start` and `end` yourself.
   Undecided papers wait in the `candidates` tab. The sync does not read that tab.
2. Run the "Update data" workflow in GitHub Actions, or wait for the 1st of the month. It opens a pull request that shows what changed.
3. Review and merge. The "Publish page" workflow then rebuilds the public page.

Preprints count. When one is published, swap its `pmid`, `citation`, `journal`, `title`, and `doi` for the journal version. The monthly run asks PubMed about every preprint row and opens an issue when one has been published, so this does not have to be watched by hand. To check at any time:

```sh
python -m qtg_map.preprints
```

By hand: `python -m qtg_map.sync --pull`. Without `--pull` it checks the copies in `data/`. Add `--species briggsae` to do one species at a time.

The sync stops, and writes nothing, when a position disagrees with the WBcel235 annotation, a gene symbol and WBGene ID do not match, a DOI or PMID is malformed, a mapping method is unknown, or a gene has no paper.

### One-time setup

- Share the Sheet as "Anyone with the link: Viewer". The workflow has no Google login.
- In the repository's Settings > Actions > General, allow GitHub Actions to create pull requests.
- In Settings > Pages, set Source to "GitHub Actions". The page is served at https://andersenlab.github.io/qtg-map/.

## Add it to CaeNDR

`qtg_map/` is a Flask blueprint that needs only Flask. Copy the folder into `src/modules/site/`, then in `application.py`:

```python
from qtg_map import qtg_map_bp

app.config["QTG_MAP_LAYOUT"] = "_layouts/default.html"
app.register_blueprint(qtg_map_bp, url_prefix="/tools/qtg-map")
```

Then add a link to the Tools menu in `templates/_includes/navbar.html` and a card in `templates/tools/tools.html`, using `url_for('qtg_map.qtg_map')`.

| Route | Returns |
|---|---|
| `/tools/qtg-map/` | The page, in the CaeNDR layout |
| `/tools/qtg-map/embed` | The map alone, for an iframe |
| `/tools/qtg-map/data.json` | The data |

To place the map inside another page, load `qtg-map.css` and `qtg-map.js` and call `QtgMap.render(element, data)`. Pass the whole object for the tabbed view, or one species' entry (`data.briggsae`) for that species alone.

## Files

| Path | Contents |
|---|---|
| `qtg_map/` | Blueprint, templates, widget, sync script, and generated `qtg.json` |
| `data/<species>_genes.csv`, `data/<species>_evidence.csv` | Last validated copy of the Sheet, per species |
| `data/reference/` | *C. elegans* gene positions from Ensembl BioMart (Ensembl Genes 116, WBcel235) |
| `qtg_map/preprints.py` | Asks PubMed whether a cited preprint is now published |
| `tests/` | Data, validation, preprint, and route tests |

## What counts

The causal gene was tested directly, for example by genome editing, transgenic rescue, or a mutant allele. Mapping is not required: a gene picked from sequence data and then tested has the method `candidate`. Fill in `qtv` only if the variant itself was validated. Without it, the gene is on the map but not bold.

## Differences from the published figure and tables

- *eak-3* and *sqst-5* are drawn at about 11.75 Mb and 1.47 Mb on chromosome III in Figure 1. The annotation puts them at 1.175 Mb and 0.147 Mb. This map uses the annotation.
- *col-182*: Tables 1 and S1 list the QTV as a deletion. [Noble *et al.* (2020)](https://doi.org/10.1534/g3.120.401336) report an insertion in N2. This map says insertion.
- *rcan-1* is in both the natural and the laboratory-adapted sections of Table 1. It is entered once, as laboratory-derived.
- A band is split by color when more than one method mapped the gene, in place of a separate color for each combination.
- The piRNA locus is the *nict-1* mapping interval (IV:15,570,359-16,004,711), not a gene.
