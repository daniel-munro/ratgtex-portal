# RatGTEx API

The API serves the current release at `/api/v5/`. Historical releases
are available as downloads. Run commands from the repository root.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -p 'test_*.py' -v
python -m flask --app api.app:api run --port 5001
```

`app:api` is the Gunicorn entry point. Set `RATGTEX_DATA_DIR` to the current
release directory (default `data/v5`). The [OpenAPI specification](../openapi.yaml)
is rendered at `/about/api/`. See `/api/v5/metadata` for the release inventory.

## Deploying the API

See the [deployment guide](../deploy/README.md) for Circus, nginx, data
locations and smoke checks. The [Circus watcher](../deploy/circus.ini)
runs Gunicorn with `--chdir /root/ratgtex-portal/api app:api`. The API loads
`../_data/predictions.json` relative to its source directory at startup.
Deploy the matching inventory with the code. For local development,
[preview the site and API together](../README.md#previewing-the-site-locally).

## Preparing v5 on the HPC

The [server-data workflow](https://github.com/daniel-munro/ratgtex-server-data)
uses this checkout's `api.prepare_release` and `api.validate_associations` modules. From
the server-data checkout run `snakemake --profile slurm all validate`.
Transfer the files listed in `manifest.json` together with the manifest.
Verify SHA-256 values before activating the release and restart workers
after switching. The v5 reader uses manifest paths and checks SQLite
metadata against the manifest without rehashing large source files during requests.
See the [site build instructions](../README.md) for the download inventory
and integration tests.

The builder writes JSON-encoded values in each SQLite `metadata(key,value)`
table. The metadata identifies the release, format, builder SHA-256, source
file hashes and row counts. Read immutable databases in read-only mode.
Use the matching server-data manifest to verify the transferred files.

- `phenotypes-v2` uses `phenotype(phenotype_id,gene_id,chromosome,start,end,data)`
  and `threshold(gene_id,value)`. Query by bare `gene_id` for every modality,
  including expression. Preserve the full canonical `phenotype_id` in responses.
  Decode `data` with zlib and little-endian float64 in metadata sample order.
  TPM includes raw-only genes and has no thresholds.
- `catalog-v2` contains `gene`, `tissue`, `exon`, `top_expressed`, `gene_status`
  and `association`. Decode status integers with the zero-based `status_labels`
  array. Independent results use `analysis` for the mapping run and `modality`
  for the selected phenotype. Use `analysis='expression'` for independent
  eQTLs and `analysis='cross_modality'` for the joint results. Order by
  `ordinal` for stable pagination within an analysis. Map snake-case fields
  to the public interface in the reader.

For changes to either builder, run `python tests/test_release.py` in
server-data with its `portal` setting pointing at this checkout.

## Phenotype and association queries

`/genotypePhenotypes` returns normalized RNA phenotype values and nominal cis associations for one gene, variant, tissue and modality:

```text
/api/v5/genotypePhenotypes?geneId=Ifnlr1&variantId=chr5:153176222&tissueId=IL&modality=splicing
```

`modality` defaults to `expression`. The same request and response structure applies to expression, isoform ratios, intron excision ratios, alternative TSS usage, alternative polyA usage, RNA stability, intron retention and RNA editing. For v5 use the full phenotype ID returned by the inventory, including the modality prefix even for expression. The `genotypePhenotypes` array contains every available phenotype belonging to the queried gene and modality, including non-significant phenotypes. Each item contains `phenotypeId`, `data`, nominal `pValue`, normalized-phenotype `slope`, `slopeSE` and testing status. Optional `phenotypeId` selects one phenotype from that gene. The shared `genotypes` array and each phenotype's `data` vector use matching sample order. `includeSampleIds=true` includes the aligned sample IDs.

`/phenotypes?geneId=Ifnlr1` provides a lightweight inventory of measured phenotypes across tissues and modalities, without reading sample vectors or genotypes. Optional tissue and modality filters narrow the inventory. Its `datasets` list distinguishes available datasets with no measurements from unavailable datasets; the latter do not prevent other datasets from being listed. The dashboard uses this inventory to align rows before progressively loading plot values. No additional prepared data are required.

`/geneExpression` provides expression-only queries for up to ten genes, with optional tissue filtering. `expressionScale=tpm` (default) returns TPM; `expressionScale=normalized` returns the released quantile-normalized, inverse-normal transformed expression. `/expressionSummary` summarizes the same scales without sending individual values. Displayed vectors receive no additional covariate adjustment. Missing gene/tissue measurements are omitted. `datasetId` identifies the data release; `genotypeDatasetId` identifies the cohort.

`/eqtl` returns published independent expression associations. `/xqtl` defaults to the joint cross-modality analysis. In v5, `analysis=RNA_editing` selects the RNA editing mapping run, while `modality=RNA_editing` alone selects joint results where an editing phenotype won. `/significantCisEqtls` returns significant cis-expression associations, with the collection key `significantCisEqtls`. These endpoints report the published mapping results; their permutation and conditional statistics are distinct from the nominal tests calculated for a selected variant.

## Nominal test model

Inference uses the released normalized phenotype, an intercept, alternate-allele dosage and the released **modality-specific covariates**. Both phenotype and genotype are residualized against centered covariates. The two-sided t test has `n - k - 2` degrees of freedom. An eight-entry per-worker cache stores covariate QR decompositions, computed lazily in RAM.

Missing hardcalls are mean-imputed for inference only. Displayed genotypes retain missing values; genotype counts and frequencies use fully called diploid biallelic samples. `maf` is minor allele frequency and `altAlleleFrequency` is alternate allele frequency. Both are null when no calls are available.

Sample identities must match the covariate matrix. Missing covariates, mismatched samples or rank-deficient covariates return `503`. Constant/nonfinite vectors and all-missing genotypes return null statistics with an explicit `associationStatus`. Variants outside the phenotype's 1 Mb cis window, or failing the release's tissue-cohort MAF and MAC filters, also return null statistics.

Responses include `pValueSource=computed`, `covariateScope=modality`, association sample count, imputed genotype count and residual degrees of freedom. Float64 CPU arithmetic can differ slightly from tensorQTL's float32 GPU arithmetic and rounded release exports. No request-time permutations or q-values are computed. The precomputed modality-specific gene/group threshold provides significance calibration; grouped modalities use the same gene-group threshold for all that gene's phenotypes. Published cross-modality associations use a distinct covariate model.

## Serving and caching

### Prediction subsets

Prediction extraction uses the release manifest's tissues and modalities
and the current gene catalog. Bulk downloads and the standalone index builder
use the corresponding site snapshot in `_data/release.json`. The model version
in `_data/predictions.json` must match the release. Point `RATGTEX_PREDICTION_DIR`
at the matching panel's ZIP directory. The v5 models use Round 11.3 and
return canonical phenotype IDs such as `expression~Dab2ip`. The extraction
request takes bare gene IDs. Deploy the inventory, downloads and ZIPs together.

`/predictions?geneId=Ifnlr1,Dab2ip&rfid=12345,67890&tissueId=Brain&modality=expression`
queries the published scores. Omit either filter for all tissues or
modalities. The response includes one row per gene, tissue, modality and phenotype.
Scores are strings to preserve the released text exactly. Vectors align to
`rfids` in request order, with nulls for RFIDs absent from that dataset. The
response separately reports unknown genes, genes with no predictions in indexed
datasets, unmatched RFIDs and unavailable tissue/modality combinations. It returns
503 if none of the requested combinations is indexed. Requests are limited to
five genes, 100 RFIDs and 2,000 output rows. Prediction responses use `no-store`.

The `predictions` target in ratgtex-server-data builds and validates the ZIPs.
To rebuild individual indexes directly, use the matching prediction downloads.
Run from the repository root with the API's Python environment:

```sh
# Pilot on the laptop, using the workflow downloads
python -m api.prepare_predictions --tissues Eye

# Full build on the VPS. The source directory contains the published TSV.gz files.
python -m api.prepare_predictions --source-dir /path/to/prediction-downloads \
  --output-dir /mnt/blockstorage/ratgtex-predictions
```

The builder reads `downloads/` and writes `api/` under
`data/predictions/{models}/{cohort}/`. The parent of the release directory
supplies the data root and `_data/predictions.json` selects the panel.
For example, `pred-round11_3-Heart-splicing.v5.tsv.gz` produces
`pred-round11_3-Heart-splicing.v5.zip`. The prediction page reads
`phenotype_stats.round11_3.v5.tsv.gz` from the same downloads directory.
Explicit directory flags take precedence over environment variables. `--tissues` and `--modalities` select inputs for a pilot or a targeted
rebuild. The builder streams and stages
one uncompressed input at a time to collect each gene's rows, then replaces
that tissue/modality ZIP atomically. Allow temporary space for the largest
uncompressed matrix plus its ZIP, in addition to any existing indexes. Keep
the source downloads for bulk access. The API opens only the selected archives
and decompresses only matching gene members.

After deploying the matching ZIPs, check an extraction on `/predict/` with
known RFIDs. If the indexes move, update the [Circus environment](#deploying-the-api)
and restart the service.

### API configuration

| Environment variable | Default | Meaning |
| --- | --- | --- |
| `RATGTEX_DATA_DIR` | Repository `data/v5` | v5 release directory |
| `RATGTEX_PREDICTION_DIR` | `data/predictions/v5/round11_3/api` | Active per-gene ZIP indexes |
| `RATGTEX_PREDICTION_DOWNLOAD_DIR` | `data/predictions/v5/round11_3/downloads` | Preview downloads and index builder inputs |
| `RATGTEX_RESPONSE_CACHE_MB` | `32` | Serialized response cache budget per worker, in MiB; `0` disables it |

Successful JSON responses are cached for five minutes within a byte budget and a 256-entry limit. Responses support weak ETags, conditional GET/HEAD and negotiated gzip. Errors are not cached. Gene and tissue reference tables load lazily under a lock; exon and independent-association records are queried from the catalog. Each catalog connection uses a 2 MiB SQLite page-cache budget. VCF handles and SQLite connections are request-local and closed after use. ZIP handles used for significant-association lookups are bounded and closed on eviction. Workers have independent caches that assume immutable release files; restart them after data updates. Measure memory before increasing worker count.

## Query conventions

- Gene IDs are rat gene symbols or annotation IDs, matched exactly or unambiguously without regard to case. `/genes?query=Cd300&limit=100&offset=0` searches the gene directory.
- Variant IDs use `chromosome:position`, with 1-based positions. `/variant` accepts `genotypeDatasetId`; genotype/phenotype queries select the cohort from the tissue. Ambiguous positions and multiallelic records cannot identify a supported biallelic variant.
- Use `tissueId` or `tissueSiteDetailId` for tissue filtering, supplying only one. Responses use `tissueSiteDetailId`. List parameters are comma-separated and deduplicated; repeated parameters and empty identifiers return `400`.
- `/eqtl`, `/xqtl`, `/significantCisEqtls` and `/exon` accept `limit` (1–1000) and `offset`. Omitting both returns the full collection. Catalog endpoints apply pagination before records enter Python memory. A significant-association ZIP member is decoded before its pagination.
- `/medianGeneExpression` supports up to 500 genes with `cluster=false`; clustering supports up to 200 genes and uses raw-TPM average-linkage clustering. Unavailable clusters have the value `"Not enough data"`.
- `pValue` is nominal; `pValueBeta` is a beta-approximated permutation p-value; `qValue` is a q-value. `slope` (also exposed as `nes` in expression associations) refers to normalized-phenotype regression, while `log2aFC` is log2 allelic fold change.
- Empty collection lookups return empty arrays. Endpoints requiring one existing resource return `404` when it is absent. Invalid parameters return `400`, unsupported variants `422`, and unavailable release data or indexes `503`. Missing/nonfinite numbers are JSON null.
