# ![RatGTEx](/assets/images/RatGTExPortal.png)

This repository contains code for the [RatGTEx web portal](https://ratgtex.org), which provides gene expression and eQTL data for different rat tissues.

There are also repositories for the RatGTEx [data pipeline](https://github.com/daniel-munro/ratgtex-pipeline) and to [process those results](https://github.com/daniel-munro/ratgtex-server-data) for this site's API and visualizations.

---

### Using Jekyll to build the site

The checked-in `_data/release.json` contains release metadata, sample counts
and mash availability. The Liquid templates in `pages/download.html` and
`pages/about_samples.html` construct download paths. Update these templates
when filenames change. Integration tests compare the rendered links with
the release manifest.

To refresh the metadata after building and validating a release,
run the following from this checkout with the release directory mounted.

```sh
python scripts/prepare_site.py --data-dir ../ratgtex-server-data/data/v5
```

`_data/modalities.yml` defines display names and order. The manifest supplies
current modality IDs through `_data/release.json`. The v4 archive uses the IDs
in `_data/versions.yml`. The prediction page uses the main release's tissues and
modalities. The API reads these from the release manifest. Copy the generated
`predictions.json` from the ratgtex-server-data `predictions` target into
`_data/` before preparing the site. It records the model version, genotype
round and counts. The model version must match the release.

A site build needs the snapshot and the visualization bundles. It does not
require a copy of the release.

```sh
npm ci
npm test
npm run build
bundle install
bundle exec jekyll build
```

### Previewing the site locally

Run `npm ci` and `bundle install` once, then create the Python environment
from the repository root (Python 3.12).

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Start the site and API together with one command.

```sh
.venv/bin/python -m scripts.preview
```

Open [the preview](http://127.0.0.1:4001/). The command rebuilds the
visualizations and Jekyll pages, then serves the temporary site and API
on loopback. Ctrl+C stops both. Restart to pick up changes. Set `SITE_PORT`
to override 4001. No separate Flask process or `http-server` is needed.

The default release is `data/v5`. Set `RATGTEX_DATA_DIR` for an external
release. The API and preview look beside the release under
`data/predictions/{models}/{cohort}/`, using `_data/predictions.json` to select
the panel. Set `RATGTEX_PREDICTION_DIR` to override the private `api/` ZIP
directory or `RATGTEX_PREDICTION_DOWNLOAD_DIR` to override the public
`downloads/` directory served at `/data/predict/`.

### Deploying the portal

See the [deployment guide](deploy/README.md) for the first v5 migration
and routine updates. Run `./deploy/deploy.sh site` to preview a static sync
or `./deploy/deploy.sh api` to preview an API sync. Both default to dry runs.
Jekyll excludes the API, deployment files and release data.

Before deploying, install the Python requirements and run the integration
tests against the matching release and built site.

```sh
RATGTEX_DATA_DIR=../ratgtex-server-data/data/v5 RATGTEX_SITE_DIR=_site python -m unittest discover -s tests
```

Serve the manifest's public downloads under `/data/v5/downloads/` and the
autocomplete file at `/data/v5/site/autocomplete.json`. Keep the manifest
and API indexes private. Check publication clearance for every tissue,
including pooled files and genotypes, before publishing. Keep earlier
bulk downloads for the archive. Forward only `/api/v5/` to Gunicorn
at `127.0.0.1:8000`, preserving the full request path and query string.
Set `RATGTEX_DATA_DIR` to the current release and `RATGTEX_PREDICTION_DIR`
to the active prediction ZIP directory. Include `_data/predictions.json`
with the API code for the published prediction panel.

### Using Rollup to bundle the visualization scripts

Use Node.js 24 (tested with 24.21.0). Install the locked dependencies, then build all four bundles:

```shell
npm ci
npm run build
```

The generated scripts live in `assets/js/` and are ignored by Git. Rebuild them after editing `src/` and before building or deploying the Jekyll site.

To build just one visualization:

```shell
npx rollup -c src/rollup/rollup.expression-map.config.js
```

The individual configurations share `src/rollup/shared.js`. Their entry points are:

| Entry point | Used for |
| --- | --- |
| `GeneExpressionViolinPlot.js` | Gene page expression plots |
| `BatchGeneExpression.js` | Expression heatmaps and top expressed genes |
| `XqtlDashboard.js` | Multimodal xQTL dashboard |
| `GeneEqtlVisualizer.js` | Gene eQTL bubble map and genotype plots |

Reusable chart classes, parsers, tooltips, and SVG export helpers live in `src/modules/`. The page templates initialize the bundles and provide jQuery, Bootstrap, and FileSaver where needed. Keep chart selections scoped to their own SVG, and use D3's `(event, datum)` event handler signature.

Run the visualization regression checks with:

```shell
npm test
```

These tests exercise rendering and interactions with representative data in jsdom. They cover tooltip isolation, cluster hover, heatmap redraws, small sample groups, sample counts, empty eQTL results, and SVG downloads. jsdom does not perform browser layout, so use the local site to review responsive layout and appearance when changing styles or dimensions.

### API docs

See [api/README.md](api/README.md) for server configuration, expression indexing, API conventions, tests, and release preparation. The API reads existing release files, uses per-gene phenotype indexes for genotype association queries, and queries exon/independent-association records through a SQLite catalog. Indexes are generated from those files without regenerating the scientific data.

Render the API doc HTML page from openapi.yaml (and add frontmatter specifying page URL):

```shell
npx @redocly/cli@1 build-docs openapi.yaml -o pages/about_api.html
python3 - <<'PYDOC'
from pathlib import Path
path = Path("pages/about_api.html")
path.write_text("---\npermalink: /about/api/\n---\n{% raw %}\n" + path.read_text() + "\n{% endraw %}\n")
PYDOC
```

### Dependencies

RatGTEx Visualizations is distributed, in part, under and subject to the provisions of licenses for:

D3.js (https://d3js.org/), Copyright (c) 2017 Mike Bostock. All rights reserved.
Licensed under the BSD 3-clause license (https://opensource.org/licenses/BSD-3-Clause); and

jQuery (https://jquery.com/), Copyright (c) 2018 The jQuery Foundation. All rights reserved.
Licensed under the MIT license (https://jquery.org/license/).

### Acknowledgements

Visualization code was adapted from the [GTEx portal visualizations](https://github.com/broadinstitute/gtex-viz).
