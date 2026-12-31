"""Lazy, process-local access to immutable release files.

No data files or native handles are opened at import time. Restart workers when
publishing a release update; caches deliberately assume immutable input files.
"""
from collections import OrderedDict
from contextlib import closing, contextmanager
from functools import cached_property
from io import BytesIO
from pathlib import Path
import json
import sqlite3
from threading import RLock
import zipfile
import zlib

import numpy as np
import pandas as pd

if __package__:
    from .association import AssociationDataError, CovariateModel
    from .prepare_release import CATALOG_FORMAT, PHENOTYPE_FORMAT
else:  # gunicorn --chdir api app:api
    from association import AssociationDataError, CovariateModel
    from prepare_release import CATALOG_FORMAT, PHENOTYPE_FORMAT


class CatalogUnavailableError(ValueError):
    """A current index is required to serve the requested collection."""


SCALES = ("tpm", "normalized")
FIELDS = {
    "tissue": "tissueSiteDetailId", "gene_id": "geneId",
    "phenotype_id": "phenotypeId", "variant_id": "variantId",
    "pval_beta": "pValueBeta", "af": "altAlleleFrequency",
    "tss_distance": "tssDistance", "pval_nominal": "pValue", "slope_se": "slopeSE",
    "position": "pos", "log2_afc": "log2aFC",
    "num_var": "numVar", "start_distance": "startDistance", "end_distance": "endDistance",
    "transcript_id": "transcriptId", "exon_id": "exonId", "exon_number": "exonNumber",
    "feature_type": "featureType", "has_twas": "hasTwas", "has_eqtl": "hasEqtl",
    "mt_gene": "mtGene", "dataset_id": "datasetId",
}


class locked_cached_property(cached_property):
    """cached_property without duplicate cold loads under threaded workers."""
    def __get__(self, instance, owner=None):
        if instance is None:
            return self
        with instance._lock:
            return super().__get__(instance, owner)


class DataStore:
    release = "v5"

    def __init__(self, root):
        self.root = Path(root).resolve()
        self._covariates = OrderedDict()
        self._lock = RLock()
        self._zip = None

    def close(self):
        with self._lock:
            if self._zip is not None:
                self._zip.close()
                self._zip = None
            self._covariates.clear()

    @locked_cached_property
    def manifest(self):
        manifest = json.loads((self.root / "manifest.json").read_text())
        if manifest["schema_version"] != 1 or manifest["release"] != self.release:
            raise CatalogUnavailableError("Incompatible release manifest.")
        return manifest

    @locked_cached_property
    def files(self):
        return {(f["kind"], f.get("tissue"), f.get("modality"), f.get("scale")): self.root / f["path"]
                for f in self.manifest["files"]}

    @locked_cached_property
    def hashes(self):
        return {Path(f["path"]).name: f["sha256"] for f in self.manifest["files"]}

    def path(self, kind, tissue=None, modality=None, scale=None):
        return self.files[kind, tissue, modality, scale]

    @locked_cached_property
    def modalities(self):
        return tuple(self.manifest["modalities"])

    @locked_cached_property
    def mapping(self):
        return self.manifest["mapping"]

    @contextmanager
    def database(self, tissue=None, modality=None, scale=None):
        if tissue is None:
            path = self.path("catalog")
            expected = dict(format=CATALOG_FORMAT, analyses=self.manifest["analyses"])
        else:
            path = self.path("phenotype_index", tissue, modality, scale)
            expected = dict(format=PHENOTYPE_FORMAT, tissue=tissue, modality=modality,
                            scale=scale, encoding="float64-little-endian-zlib-v1")
        expected.update(release=self.release, builder_sha256=self.manifest["builder_sha256"])
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
            db.row_factory = sqlite3.Row
            meta = {k: json.loads(v) for k, v in db.execute("SELECT key,value FROM metadata")}
            if (any(meta.get(k) != v for k, v in expected.items()) or not meta.get("sources")
                    or any(self.hashes.get(k) != v for k, v in meta["sources"].items())):
                raise CatalogUnavailableError("Index does not match the release.")
            yield db, meta

    @locked_cached_property
    def tissue_info(self):
        return [dict(tissueSiteDetailId=t["tissue"], tissueSiteDetailAbbr=t["tissue"],
                     tissueSiteDetail=t["name"], tissueSite=t["site"], colorHex=t["color_hex"],
                     colorRgb=t["color_rgb"], dataset=t["genotype_panel"], datasetId=f"ratgtex_{self.release}",
                     rnaSeqSampleCount=t["sample_count"], rnaSeqAndGenotypeSampleCount=t["sample_count"],
                     expressedGeneCount=t["expressed_gene_count"], eGeneCount=t["egene_count"],
                     hasEGenes=t["egene_count"] > 0, sourceDatasets=t["source_datasets"])
                for t in self.manifest["tissues"]]

    @locked_cached_property
    def genes(self):
        with self.database() as (db, _):
            frame = pd.read_sql_query("SELECT * FROM gene", db).rename(columns=FIELDS)
        for column in ("hasEqtl", "hasTwas"):
            frame[column] = frame[column].map({"True": True, "False": False})
        return frame.set_index("geneId").fillna("")

    def status_for(self, genes):
        with self.database() as (db, meta):
            sql = "SELECT * FROM gene_status WHERE gene_id IN (" + ",".join("?" for _ in genes) + ")"
            frame = pd.read_sql_query(sql, db, params=genes, index_col=["gene_id", "tissue"])
            # The catalog stores each status as an index into its label list.
            labels = meta["status_labels"]
            return frame.map(lambda code: labels[code])

    @locked_cached_property
    def top_expression(self):
        with self.database() as (db, _):
            frame = pd.read_sql_query("SELECT * FROM top_expressed ORDER BY rowid", db).rename(columns=FIELDS)
        frame["mtGene"] = frame.mtGene == "True"
        return frame

    @locked_cached_property
    def median_expression(self):
        return pd.read_csv(self.path("median_tpm"), sep="\t", index_col="gene_id").rename_axis("geneId")

    def catalog_records(self, collection, gene, tissues=None, modality=None, limit=None, offset=0,
                        analysis="cross_modality"):
        table, order = ("exon", "rowid") if collection == "exon" else ("association", "ordinal")
        where, params = ["gene_id = ?"], [gene]
        if table == "association":
            where.append("analysis = ?")
            params.append("expression" if collection == "eqtl" else analysis)
        if tissues is not None:
            where.append("tissue IN (" + ",".join("?" for _ in tissues) + ")")
            params.extend(tissues)
        if modality is not None:
            where.append("modality = ?")
            params.append(modality)
        source = f" FROM {table} WHERE " + " AND ".join(where)
        sql = "SELECT *" + source + " ORDER BY " + order
        with self.database() as (db, _):
            if limit is not None:
                total = db.execute("SELECT count(*)" + source, params).fetchone()[0]
                sql += " LIMIT ? OFFSET ?"
                params.extend([limit, offset])
            rows = [{FIELDS.get(k, k): row[k] for k in row.keys() if k != "ordinal"}
                    for row in db.execute(sql, params)]
            return rows, len(rows) if limit is None else total

    def significant_associations(self, gene):
        with self._lock:
            if self._zip is None:
                self._zip = zipfile.ZipFile(self.path("significant_eqtls"))
            try:
                data = self._zip.read(f"{gene}.tsv")
            except KeyError:
                return pd.DataFrame()
        frame = pd.read_csv(BytesIO(data), sep="\t", float_precision="round_trip").rename(columns=FIELDS)
        frame[["chromosome", "pos"]] = frame.variantId.str.split(":", expand=True)
        frame["pos"] = frame.pos.astype(int)
        frame["nes"] = frame.slope
        return frame

    def _phenotype_rows(self, tissue, modality, gene, with_data=True, scale="normalized"):
        with self.database(tissue, modality, scale) as (db, meta):
            fields = "phenotype_id,chromosome,start,end" + (",data" if with_data else "")
            rows = db.execute(f"SELECT {fields} FROM phenotype WHERE gene_id=? ORDER BY phenotype_id",
                              (gene,)).fetchall()
            threshold = db.execute("SELECT value FROM threshold WHERE gene_id=?", (gene,)).fetchone()
            return rows, meta["samples"], threshold[0] if threshold else None

    def expression(self, tissue, gene, scale="tpm"):
        rows, samples, _ = self._phenotype_rows(tissue, "expression", gene, scale=scale)
        if not rows:
            return None
        row, = rows
        return pd.Series(np.frombuffer(zlib.decompress(row["data"]), dtype="<f8"), index=samples)

    def vcf_path(self, dataset):
        if dataset != self.manifest["genotype_panel"]:
            raise CatalogUnavailableError("Panel does not match the release.")
        return self.path("genotypes")

    @locked_cached_property
    def tissues(self):
        return [row["tissueSiteDetailId"] for row in self.tissue_info]

    @locked_cached_property
    def datasets(self):
        return {row["tissueSiteDetailId"]: row["dataset"] for row in self.tissue_info}

    @locked_cached_property
    def gene_lookup(self):
        lookup = {}
        for gene in self.genes.index:
            key = gene.casefold()
            lookup[key] = gene if key not in lookup else None
        return lookup

    def resolve_gene(self, gene):
        return gene if gene in self.genes.index else self.gene_lookup.get(gene.casefold())

    def covariate_model(self, tissue, modality):
        with self._lock:
            key = (tissue, modality)
            if key in self._covariates:
                model = self._covariates.pop(key)
            else:
                path = self.path("covariates", tissue, modality)
                # Check the raw header before pandas can rename duplicate IDs.
                with path.open() as handle:
                    samples = handle.readline().rstrip("\n\r").split("\t")[1:]
                if len(samples) != len(set(samples)) or any(not sample for sample in samples):
                    raise AssociationDataError("Duplicate or empty covariate sample IDs.")
                model = CovariateModel.from_frame(pd.read_csv(path, sep="\t", index_col=0).T)
            self._covariates[key] = model
            while len(self._covariates) > 8:
                self._covariates.popitem(last=False)
            return model

    def nominal_associations(self, tissue, modality, phenotypes, genotypes):
        """Infer with released modality-specific covariates, never plot-scale TPM."""
        model = self.covariate_model(tissue, modality)
        if (not phenotypes.columns.is_unique or set(phenotypes.columns) != set(model.samples)
                or not set(model.samples).issubset(genotypes.index)):
            raise AssociationDataError("Phenotype, covariate and VCF samples do not match.")
        results = model.test(phenotypes.loc[:, list(model.samples)].to_numpy(),
                             genotypes.reindex(model.samples).to_numpy(dtype=float))
        cohort = self.path("rat_ids", tissue).read_text().split()
        if not set(cohort).issubset(genotypes.index):
            raise AssociationDataError("Mapping cohort samples are absent from the VCF.")
        called = genotypes.reindex(cohort).to_numpy(dtype=float)
        called = called[np.isfinite(called)]
        mac = min(called.sum(), 2 * len(called) - called.sum()) if len(called) else 0
        if len(called) and (mac < self.mapping["min_mac"] or mac / (2 * len(called)) < self.mapping["min_maf"]):
            results = [{**result, "pValue": None, "slope": None, "slopeSE": None,
                        "associationStatus": "variant_below_mapping_filter"} for result in results]
        return results

    def phenotype_metadata(self, tissue, modality, gene):
        """List measured phenotypes without reading or decompressing sample blobs."""
        rows, samples, threshold = self._phenotype_rows(tissue, modality, gene, with_data=False)
        return [{"phenotypeId": phenotype, "geneId": gene, "modality": modality,
                 "tissueSiteDetailId": tissue, "chromosome": chrom,
                 "start": start + 1, "end": end, "sampleCount": len(samples),
                 "pValueThreshold": threshold} for phenotype, chrom, start, end in rows]

    def phenotypes(self, tissue, modality, gene):
        rows, samples, threshold = self._phenotype_rows(tissue, modality, gene)
        vectors, loci = {}, {}
        for phenotype, chrom, start, end, blob in rows:
            vectors[phenotype] = np.frombuffer(zlib.decompress(blob), dtype="<f8").copy()
            # tensorQTL converts BED start to 1-based coordinates.
            loci[phenotype] = (chrom, start + 1, end)
        return pd.DataFrame.from_dict(vectors, orient="index", columns=samples), loci, threshold
