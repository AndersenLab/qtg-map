# CaeNDR QTG map

An interactive version of Figure 1 from [Evans *et al.* (2021)](https://doi.org/10.1016/j.tig.2021.06.005): validated quantitative trait genes (QTGs) on the *C. elegans* chromosomes. Hover for details, click to open the paper.

The map holds the review's 37 genes plus later additions. The data live in a [Google Sheet](https://docs.google.com/spreadsheets/d/1vsYSvpI012brj0hOYP_8pj5bKcRpwkCOQv1jzshNCHI/edit). The site never reads the Sheet directly. A sync step checks it and writes `qtg_map/qtg.json`, so a typo in the Sheet cannot break the page.

## Run it

```sh
pip install -r requirements.txt
python app.py                            # http://127.0.0.1:5000
python app.py --build dist/index.html    # one self-contained HTML file
python -m pytest
```

## Update the data

1. Edit the Sheet. A new paper for a known gene is one row in `evidence`. A new gene also needs one row in `genes`, where the name alone is enough: the sync fills in the ID and position. For a name too new for the annotation, also give the WBGene ID.
   Undecided papers wait in the `candidates` tab. The sync does not read that tab.
2. Run the "Update data" workflow in GitHub Actions, or wait for the 1st of the month. It opens a pull request that shows what changed.
3. Review and merge. The "Publish page" workflow then rebuilds the public page.

By hand: `python -m qtg_map.sync --pull`. Without `--pull` it checks the copies in `data/`.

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

To place the map inside another page, load `qtg-map.css` and `qtg-map.js` and call `QtgMap.render(element, data)`.

## Files

| Path | Contents |
|---|---|
| `qtg_map/` | Blueprint, templates, widget, sync script, and generated `qtg.json` |
| `data/genes.csv`, `data/evidence.csv` | Last validated copy of the Sheet |
| `data/reference/` | Gene positions from Ensembl BioMart (Ensembl Genes 116, WBcel235) |
| `tests/` | Data, validation, and route tests |

## What counts

The causal gene was tested directly, for example by genome editing, transgenic rescue, or a mutant allele. Mapping is not required: a gene picked from sequence data and then tested has the method `candidate`. Fill in `qtv` only if the variant itself was validated. Without it, the gene is on the map but not bold.

## Differences from the published figure and tables

- *eak-3* and *sqst-5* are drawn at about 11.75 Mb and 1.47 Mb on chromosome III in Figure 1. The annotation puts them at 1.175 Mb and 0.147 Mb. This map uses the annotation.
- *col-182*: Tables 1 and S1 list the QTV as a deletion. [Noble *et al.* (2020)](https://doi.org/10.1534/g3.120.401336) report an insertion in N2. This map says insertion.
- *rcan-1* is in both the natural and the laboratory-adapted sections of Table 1. It is entered once, as laboratory-derived.
- A band is split by color when more than one method mapped the gene, in place of a separate color for each combination.
- The piRNA locus is the *nict-1* mapping interval (IV:15,570,359-16,004,711), not a gene.
