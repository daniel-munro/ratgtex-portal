"""API integration tests with tiny release files, indexed VCFs, and ZIP archives."""
import gzip
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
import pandas as pd
import pysam
from werkzeug.test import Client

from api.app import create_app, genotype
from api import prepare_release
from api.data_store import DataStore
from api.prepare_release import build_catalog, build_phenotypes, sha256
from api.prepare_predictions import build_index as build_prediction_index
from api.predictions import COHORT, MODELS, archive_path
from scripts.preview import preview_app


class APITest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / MODELS
        samples = [f"s{i}" for i in range(1, 6)]
        tissue = dict(tissue="Brain", name="Brain", site="Brain", color_hex="123456",
                      color_rgb="18,52,86", genotype_panel="cohort", sample_count=5,
                      expressed_gene_count=2, egene_count=1)
        self.write("tissues.tsv", [tissue])
        tissue["source_datasets"] = ["Brain"]
        self.write("genes.tsv", [dict(gene_id=g, chromosome="chr1", start=1, end=100, strand="+",
                                      tss=1, description="A test gene", has_eqtl=True, has_twas=False)
                                 for g in ["GeneA", "GeneB", "Empty"]])
        self.write("status.tsv", [
            dict(gene_id=gene, tissue="Brain", expression=status, splicing="unavailable", cross_modality="tested")
            for gene, status in [("Empty", "unavailable"), ("GeneA", "significant"), ("GeneB", "available")]])
        self.write("median.tsv.gz", [dict(gene_id="GeneA", Brain=3), dict(gene_id="GeneB", Brain=2)])
        self.write("top.tsv", [dict(tissue="Brain", gene_id=g, median=v, chromosome="chr1",
                                    mt_gene=mt, dataset_id="ratgtex_v5", unit="TPM")
                               for g, v, mt in [("GeneA", 3, False), ("GeneB", 2, True)]])
        self.write("exons.tsv", [dict(chromosome="chr1", start=start, end=start+2, strand="+",
                                      gene_id="GeneA", transcript_id="tx", exon_id=f"e{i}",
                                      exon_number=i, feature_type="exon")
                                 for i, start in enumerate([1, 10], 1)])
        assoc = dict(tissue="Brain", gene_id="GeneA", variant_id="chr1:10", ref="A", alt="G",
                     pval_beta=.01, log2_afc=.5, rank=1, af=.75, pval_nominal=1e-8, slope=.2,
                     slope_se=.05, chromosome="chr1", position=10, start_distance=9, end_distance=9,
                     tss_distance=9, num_var=10, modality="expression", phenotype_id="expression~GeneA")
        splice = dict(assoc, modality="splicing", phenotype_id="splicing~GeneA__intron1", rank=2)
        independent = {}
        for analysis, rows in [("expression", [assoc]), ("splicing", [splice]), ("cross_modality", [assoc, splice])]:
            independent[analysis] = self.root / f"{analysis}.tsv"
            self.write(independent[analysis], rows)
        self.catalog_args = (self.root / "catalog.db", "v5", self.root / "genes.tsv", self.root / "exons.tsv",
                             self.root / "tissues.tsv", self.root / "status.tsv", self.root / "top.tsv", independent)
        build_catalog(*self.catalog_args)
        files = []
        def register(kind, name, **dims):
            files.append(dict(kind=kind, path=name, **dims))
        register("catalog", "catalog.db")
        register("median_tpm", "median.tsv.gz")
        register("genotypes", "geno/cohort.rn8.vcf.gz")
        register("significant_eqtls", "pairs.zip")
        register("rat_ids", "ids.txt", tissue="Brain")
        (self.root / "ids.txt").write_text("\n".join(samples))
        with zipfile.ZipFile(self.root / "pairs.zip", "w") as archive:
            archive.writestr("GeneA.tsv", "gene_id\ttissue\tvariant_id\tpval_nominal\tslope\nGeneA\tBrain\tchr1:10\t1.23456789e-8\t0.2\n")
        for mode, covariate in [("expression", [0, 1, 0, -1, 0]), ("splicing", [1, 0, -1, 0, 1])]:
            self.write(f"covar.{mode}.tsv", [{"ID": "pc", **dict(zip(samples, covariate))}])
            register("covariates", f"covar.{mode}.tsv", tissue="Brain", modality=mode)
        sources = [*self.catalog_args[2:-1], *independent.values()]
        for mode, scale, vectors in [
            ("expression", "tpm", [("GeneA", [1, 2, 3, 4, 5])]),
            ("expression", "normalized", [("GeneA", [-2, -1, 0, 1, 2])]),
            ("splicing", "normalized", [("GeneA__intron1", [-2, -1, 0, 1, 2]),
                                        ("GeneA__intron2", [1]*5), ("GeneB__intron1", [1, 2, 3, 4, 5])])]:
            base = self.root / f"{mode}.{scale}"
            bed, annotations = Path(f"{base}.bed.gz"), Path(f"{base}.annotations.tsv")
            self.write(bed, [{"#chr": "chr1", "start": 0, "end": 1, "phenotype_id": f"{mode}~{name}",
                              **dict(zip(samples, values))} for name, values in vectors])
            rows = [dict(tissue="Brain", modality=mode, phenotype_id=f"{mode}~{name}", gene_id=name.split("__")[0],
                         chromosome="chr1", start=0, end=1, normalized=1, unnormalized=1) for name, _ in vectors]
            self.write(annotations, rows)
            threshold = None
            if scale == "normalized":
                threshold = Path(f"{base}.threshold.tsv")
                self.write(threshold, [dict(rows[0], pval_nominal_threshold=.001 if mode == "expression" else .002)])
            build_phenotypes(f"{base}.db", "v5", "Brain", mode, scale, bed, annotations, threshold)
            register("phenotype_index", base.name + ".db", tissue="Brain", modality=mode, scale=scale)
            sources.extend([bed, annotations])
            if threshold is not None:
                sources.append(threshold)
        files.extend(dict(kind="source", path=f.name, sha256=sha256(f)) for f in sources)
        for entry in files:
            entry.setdefault("sha256", "")
        manifest = dict(schema_version=1, release="v5", genotype_panel="cohort", tissues=[tissue],
                        modalities=["expression", "splicing"], analyses=list(independent), files=files,
                        mapping=dict(min_mac=2, min_maf=.01, cis_window_bp=1000000),
                        builder_sha256=sha256(prepare_release.__file__))
        (self.root / "manifest.json").write_text(json.dumps(manifest))
        (self.root / "geno").mkdir()
        vcf = self.root / "geno/cohort.rn8.vcf"
        header = pysam.VariantHeader()
        header.contigs.add("chr1", length=1000)
        header.formats.add("GT", 1, "String", "Genotype")
        for sample in ["s1", "s2", "s3", "s4", "s5"]:
            header.add_sample(sample)
        with pysam.VariantFile(vcf, "w", header=header) as handle:
            # This deletion overlaps chr1:10 but must not hide the exact SNP.
            for position, alleles, calls in [(9, ("AA", "A"), [(0, 0)] * 4),
                    (10, ("A", "G"), [(1, 1), (1, 0), (None, 1), (None, None)]),
                    (20, ("A", "G"), [(None, None)] * 4),
                    (30, ("A", "G", "T"), [(0, 1)] * 4),
                    (50, ("A", "G"), [(0, 0), (0, 1), (1, 1), (0, 0), (0, 1)])]:
                rec = handle.new_record(contig="chr1", start=position - 1, alleles=alleles)
                for sample, call in zip(header.samples, calls):
                    rec.samples[sample]["GT"] = call
                handle.write(rec)
        pysam.tabix_compress(str(vcf), str(vcf) + ".gz", force=True)
        pysam.tabix_index(str(vcf) + ".gz", preset="vcf", force=True)
        self.store = DataStore(self.root)
        self.app = create_app({"TESTING": True, "RESPONSE_CACHE_BYTES": 0}, self.store)
        self.client = self.app.test_client()

    def tearDown(self):
        self.store.close()
        self.temp.cleanup()

    def write(self, name, rows):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(path, sep="\t", index=False)

    def get(self, path):
        result = self.client.get("/api/v5/" + path)
        self.assertEqual(result.status_code, 200, result.json)
        json.loads(result.data, parse_constant=lambda value: self.fail("Nonstandard JSON: " + value))
        return result.json

    def phenotype(self, query):
        response = self.get(query)
        return {**response, **response["genotypePhenotypes"][0]}

    def test_startup_is_lazy_and_paths_are_independent_of_cwd(self):
        app = create_app({"DATA_DIR": self.root / "nonexistent", "TESTING": True})
        store = app.extensions["ratgtex_store"]
        self.assertNotIn("genes", store.__dict__)
        self.assertNotIn("tissue_info", store.__dict__)
        self.assertEqual(app.test_client().get("/unknown").status_code, 404)
        self.get("metadata")
        self.assertNotIn("median_expression", self.store.__dict__)
        self.assertNotIn("genes", self.store.__dict__)

    def test_gene_status(self):
        genes = self.get("gene?geneId=GeneB,GeneA,Empty")["gene"]
        rows = [gene["statusInTissue"][0] for gene in genes]
        self.assertEqual(rows[0]["tissueSiteDetailId"], "Brain")
        self.assertEqual(rows[0]["modalities"], {
            "expression": "available", "splicing": "unavailable",
            "cross_modality": "tested",
        })
        self.assertEqual([(r["expressed"], r["testedEqtl"], r["eqtl"]) for r in rows],
                         [(True, False, False), (True, True, True), (False, False, False)])
        self.assertEqual(self.get("genes?query=GeneB")["gene"], genes[:1])

    def test_collections_and_association_statistics(self):
        self.assertEqual(self.get("tissueInfo")["tissueInfo"][0]["tissueSiteDetailId"], "Brain")
        gene = self.get("gene?geneId=GENEA,missing,GeneA")
        self.assertEqual([row["geneId"] for row in gene["gene"]], ["GeneA"])
        self.assertEqual(gene["notFound"], ["missing"])
        self.assertIs(gene["gene"][0]["statusInTissue"][0]["expressed"], True)
        self.assertNotIn("expr_Brain", gene["gene"][0])
        self.assertEqual(self.get("exon?geneId=GeneA")["exon"][0]["start"], 1)
        eqtl = self.get("eqtl?geneId=GeneA&tissueId=Brain")["eqtl"][0]
        self.assertEqual(eqtl["log2aFC"], .5)
        self.assertEqual(eqtl["slopeSE"], .05)
        self.assertEqual(self.get("xqtl?geneId=GeneA&modality=expression")["xqtl"][0]["phenotypeId"], "expression~GeneA")
        association = self.get("significantCisEqtls?geneId=GeneA")["significantCisEqtls"][0]
        self.assertEqual(association["slope"], association["nes"])
        self.assertEqual(association["pValue"], 1.23456789e-8)
        self.assertEqual(self.get("significantCisEqtls?geneId=Empty")["significantCisEqtls"], [])

    def test_canonical_endpoints(self):
        meta = self.get("metadata")
        self.assertIn("/api/v5/genotypePhenotypes", meta["endpoints"])
        self.assertIn("/api/v5/significantCisEqtls", meta["endpoints"])
        self.assertNotIn("endpointAliases", meta)
        self.assertEqual(self.client.get("/api/v4/metadata").status_code, 404)
        self.assertEqual(self.client.get("/api/v4/predictions").status_code, 404)
        for path in ["dyneqtl", "genotypeExpression", "singleTissueEqtl"]:
            self.assertEqual(self.client.get("/api/v5/" + path).status_code, 404)

    def test_reject_mismatched_prediction_models(self):
        with patch("api.predictions.MODELS", "other"):
            with self.assertRaisesRegex(ValueError, "Prediction models"):
                create_app(store=self.store)

    @patch.dict(os.environ, clear=False)
    def test_prediction_workflow_paths_and_overrides(self):
        panel = self.root.parent / "predictions" / MODELS / COHORT
        os.environ.pop("RATGTEX_PREDICTION_DIR", None)
        os.environ.pop("RATGTEX_PREDICTION_DOWNLOAD_DIR", None)
        for base in (panel, self.root / "custom"):
            if base != panel:
                os.environ["RATGTEX_PREDICTION_DIR"] = str(base / "api")
                os.environ["RATGTEX_PREDICTION_DOWNLOAD_DIR"] = str(base / "downloads")
            source = base / "downloads" / f"pred-{COHORT}-Brain-expression.{MODELS}.tsv.gz"
            source.parent.mkdir(parents=True)
            score = "0.5" if base == panel else "0.8"
            with gzip.open(source, "wt") as handle:
                handle.write(f"phenotype_id\t001\nexpression~GeneA\t{score}\n")
            archive = base / "api" / f"pred-{COHORT}-Brain-expression.{MODELS}.zip"
            build_prediction_index(source, archive, modality="expression")
            app = create_app({"TESTING": True, "DATA_DIR": self.root}, self.store)
            with patch("scripts.preview.api", app):
                client = Client(preview_app(str(self.root / "site")))
                result = client.get("/api/v5/predictions?geneId=GeneA&rfid=001&modality=expression")
                self.assertEqual(result.json["predictions"][0]["values"], [score])
                with client.get("/data/predict/" + source.name) as download:
                    self.assertEqual(download.mimetype, "application/gzip")
                    self.assertNotIn("Content-Encoding", download.headers)
                    self.assertEqual(download.headers["Content-Disposition"], f"attachment; filename={source.name}")
                    self.assertEqual(download.data, source.read_bytes())

    def test_predictions_preserve_scores_and_align_rfids_across_modalities(self):
        output = self.root / "blockstorage"
        self.app.config["PREDICTION_DIR"] = output
        source = self.root / "source.tsv.gz"
        for modality, contents in [
            ("expression", "phenotype_id\t002\t001\nexpression~GeneA\t0.012345678\t-0.30000000\n"),
            ("splicing", "phenotype_id\t003\t002\nsplicing~GeneA__1\t1.0\t2.0\nsplicing~GeneB__1\t3.0\t4.0\nsplicing~GeneA__2\t5.0\t6.0\n"),
        ]:
            if modality == "splicing":
                response = self.client.get("/api/v5/predictions?geneId=GeneA&rfid=001&modality=splicing")
                self.assertEqual(response.status_code, 503)
            with gzip.open(source, "wt") as handle:
                handle.write(contents)
            build_prediction_index(source, archive_path(output, "Brain", modality),
                                   modality=modality)

        response = self.client.get("/api/v5/predictions?geneId=genea,Empty,unknown&rfid=001,002,003,999&tissueId=Brain")
        self.assertEqual(response.status_code, 200, response.json)
        self.assertIn("no-store", response.headers["Cache-Control"])
        result = response.json
        self.assertEqual(result["rfids"], ["001", "002", "003", "999"])
        self.assertEqual(result["unmatchedRfids"], ["999"])
        self.assertEqual(result["unknownGenes"], ["unknown"])
        self.assertEqual(result["genesWithoutPredictions"], ["Empty"])
        self.assertEqual(result["cohort"], COHORT)
        self.assertEqual(result["unavailableDatasets"], [])
        self.assertEqual(
            [(row["modality"], row["phenotypeId"], row["values"]) for row in result["predictions"]],
            [
                ("expression", "expression~GeneA", ["-0.30000000", "0.012345678", None, None]),
                ("splicing", "splicing~GeneA__1", [None, "2.0", "1.0", None]),
                ("splicing", "splicing~GeneA__2", [None, "6.0", "5.0", None]),
            ],
        )
        self.assertEqual(
            self.client.get("/api/v5/predictions?geneId=GeneA&rfid=001&modality=isoforms").status_code, 400
        )

    def test_parameter_errors_are_json_and_not_cached(self):
        cases = ["gene", "gene?geneId=", "gene?geneId=GeneA,,GeneB", "gene?geneId=GeneA&geneId=GeneB",
                 "geneExpression?geneId=GeneA&tissueId=invalid", "geneExpression?geneId=GeneA&expressionScale=log",
                 "geneExpression?geneId=GeneA&includeSampleIds=1", "topExpressedGene?tissueId=Brain&filterMtGene=[]",
                 "eqtl?geneId=GeneA,GeneB", "eqtl?geneId=GeneA&limit=0", "eqtl?geneId=GeneA&limit=no",
                 "geneExpression?geneId=GeneA&tissueId=Brain&tissueSiteDetailId=Brain", "variant?variantId=chr1:10&genotypeDatasetId=unknown"]
        for path in cases:
            with self.subTest(path=path):
                response = self.client.get("/api/v5/" + path)
                self.assertEqual(response.status_code, 400, response.json)
                self.assertIn("error", response.json)
                self.assertIn("no-store", response.headers["Cache-Control"])

    def test_catalog_filters_counts_order_and_numeric_values(self):
        page = self.get("xqtl?geneId=GeneA&limit=1&offset=1")
        self.assertEqual(page["pagination"], dict(total=2, limit=1, offset=1))
        self.assertEqual(page["xqtl"][0]["rank"], 2)
        self.assertIsNone(page["xqtl"][0]["log2aFC"])
        filtered = self.get("xqtl?geneId=GeneA&modality=expression&limit=1")
        self.assertEqual(filtered["pagination"]["total"], 1)
        self.assertEqual(filtered["xqtl"][0]["pValue"], 1e-8)
        self.assertEqual(self.get("exon?geneId=GeneA&offset=1")["exon"][0]["start"], 10)
        self.assertEqual(self.store.catalog_records("exon", "GeneA' OR 1=1 --")[0], [])

    def test_catalog_missing_stale_and_invalid_are_service_errors(self):
        query = "/api/v5/exon?geneId=GeneA"
        self.store.hashes["exons.tsv"] = "stale"
        with self.assertLogs(self.app.logger, level="ERROR"):
            self.assertEqual(self.client.get(query).status_code, 503)
            (self.root / "catalog.db").write_bytes(b"invalid")
            self.assertEqual(self.client.get(query).status_code, 503)
            (self.root / "catalog.db").unlink()
            self.assertEqual(self.client.get(query).status_code, 503)

    def test_failed_catalog_preparation_preserves_published_database(self):
        before = sha256(self.catalog_args[0])
        with (self.root / "exons.tsv").open("a") as handle:
            handle.write("wrong width\n")
        with self.assertRaises(ValueError):
            build_catalog(*self.catalog_args)
        self.assertEqual(before, sha256(self.catalog_args[0]))

    def test_expression_scales_samples_and_missing_genes(self):
        row = self.get("geneExpression?geneId=GENEA&tissueId=Brain&includeSampleIds=true")["geneExpression"][0]
        self.assertEqual(row["data"], [1, 2, 3, 4, 5])
        self.assertEqual(row["sampleIds"], ["s1", "s2", "s3", "s4", "s5"])
        norm = self.get("geneExpression?geneId=GeneA&expressionScale=normalized")["geneExpression"][0]
        self.assertEqual(norm["data"], [-2, -1, 0, 1, 2])
        self.assertNotIn("sampleIds", norm)
        self.assertEqual(self.get("geneExpression?geneId=Empty")["geneExpression"], [])
        summary = self.get("expressionSummary?geneId=GeneA")["expressionSummary"][0]
        self.assertEqual([summary[key] for key in ["min", "q1", "median", "q3", "max", "mean"]], [1, 2, 3, 4, 5, 3])

    def test_genotypes_frequency_and_missing_values(self):
        result = self.phenotype("genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:10&includeSampleIds=true")
        self.assertEqual(result["genotypes"], [2, 1, None, None, None])
        self.assertEqual(result["altAlleleFrequency"], .75)
        self.assertEqual(result["maf"], .25)
        self.assertEqual(result["calledSampleCount"], 2)
        self.assertEqual(result["missingGenotypeCount"], 3)
        self.assertIsNone(result["pValue"])
        self.assertEqual(result["associationStatus"], "variant_below_mapping_filter")
        self.assertEqual(result["pValueSource"], "computed")
        self.assertEqual(len(result["data"]), len(result["sampleIds"]))
        missing = self.phenotype("genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:20")
        self.assertIsNone(missing["maf"])
        self.assertIsNone(missing["altAlleleFrequency"])
        self.assertIsNone(missing["pValue"])
        multi = self.client.get("/api/v5/genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:30")
        self.assertEqual(multi.status_code, 422)
        self.assertEqual(self.client.get("/api/v5/genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:999").status_code, 404)
        self.assertIsNone(genotype((0, None)))
        self.assertIsNone(genotype((1,)))
        self.assertIsNone(genotype((0, 2)))

    def test_genotype_phenotypes_use_normalized_values(self):
        result = self.get("genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:50")
        self.assertEqual(result["genotypePhenotypes"][0]["data"], [-2, -1, 0, 1, 2])
        self.assertEqual(result["associationPhenotypeScale"], "normalized")
        self.assertEqual(result["modality"], "expression")
        self.assertEqual(result["unit"], "normalized phenotype")

    def test_exact_variant_lookup_and_dataset_selection(self):
        result = self.get("variant?variantId=chr1:10,chr1:999,chr1:0,invalid,chr1:30&genotypeDatasetId=cohort")
        self.assertEqual(len(result["variant"]), 1)
        self.assertEqual(result["variant"][0]["ref"], "A")
        self.assertEqual(result["notFound"], ["chr1:999", "chr1:0", "invalid", "chr1:30"])

    def test_nominal_expression_uses_normalized_values_and_no_pvalue_archive(self):
        normalized = self.phenotype("genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:50")
        self.assertEqual(normalized["associationStatus"], "ok")
        self.assertGreater(normalized["pValue"], 0)
        self.assertEqual(normalized["associationSampleCount"], 5)
        self.assertEqual(normalized["degreesOfFreedom"], 2)

    def test_multimodal_index_and_association_endpoint(self):
        samples = [f"s{i}" for i in range(1, 6)]
        query = "genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:50&modality=splicing&includeSampleIds=true"
        # Prime only the small reference/covariate tables, before the guard.
        self.store.genes
        self.store.tissues
        self.store.datasets
        self.store.covariate_model("Brain", "splicing")
        with patch("api.data_store.pd.read_csv", side_effect=AssertionError("No full matrices should load")):
            result = self.get(query)
        self.assertEqual(result["sampleIds"], samples)
        self.assertEqual(result["pValueThreshold"], .002)
        self.assertEqual([r["phenotypeId"] for r in result["genotypePhenotypes"]], ["splicing~GeneA__intron1", "splicing~GeneA__intron2"])
        self.assertEqual(result["genotypePhenotypes"][0]["associationStatus"], "ok")
        self.assertEqual(result["genotypePhenotypes"][1]["associationStatus"], "no_residual_phenotype_variation")
        self.assertEqual(len(self.get(query + "&phenotypeId=splicing~GeneA__intron1")["genotypePhenotypes"]), 1)
        self.assertEqual(self.get(query + "&phenotypeId=splicing~GeneB__intron1")["genotypePhenotypes"], [])
        self.assertEqual(self.client.get("/api/v5/" + query.replace("modality=splicing", "modality=invalid")).status_code, 400)
        self.store.hashes["splicing.normalized.threshold.tsv"] = "stale"
        with self.assertLogs(self.app.logger, level="ERROR"):
            self.assertEqual(self.client.get("/api/v5/" + query).status_code, 503)

    def test_phenotype_inventory_does_not_read_sample_vectors(self):
        (self.root / "splicing.normalized.db").unlink()
        with patch("api.data_store.zlib.decompress", side_effect=AssertionError("Inventory must not decompress values")):
            result = self.get("phenotypes?geneId=GeneA&tissueId=Brain")
        self.assertEqual(len(result["phenotypes"]), 1)
        phenotype = result["phenotypes"][0]
        self.assertEqual(phenotype["phenotypeId"], "expression~GeneA")
        self.assertEqual(phenotype["sampleCount"], 5)
        self.assertEqual(phenotype["pValueThreshold"], .001)
        self.assertNotIn("data", phenotype)
        self.assertEqual(result["datasets"][0], {"modality": "expression", "tissueSiteDetailId": "Brain", "status": "ready", "phenotypeCount": 1})
        self.assertTrue(all(d["status"] == "unavailable" for d in result["datasets"][1:]))
        partial = self.client.get("/api/v5/phenotypes?geneId=GeneA&tissueId=Brain")
        self.assertIn("no-store", partial.headers["Cache-Control"])
        available = self.client.get("/api/v5/phenotypes?geneId=GeneA&tissueId=Brain&modality=expression")
        self.assertNotIn("no-store", available.headers["Cache-Control"])
        empty = self.get("phenotypes?geneId=Empty&tissueId=Brain&modality=expression")
        self.assertEqual(empty["phenotypes"], [])
        self.assertEqual(empty["datasets"][0]["status"], "ready")
        self.assertEqual(empty["datasets"][0]["phenotypeCount"], 0)
        self.assertEqual(self.client.get("/api/v5/phenotypes?geneId=GeneA&modality=bad").status_code, 400)

    def test_missing_and_stale_indexes_fail_without_matrix_fallback(self):
        query = "/api/v5/genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:50"
        index = self.root / "expression.normalized.db"
        index.unlink()
        with self.assertLogs(self.app.logger, level="ERROR"):
            self.assertEqual(self.client.get(query).status_code, 503)

    def test_association_sample_alignment_and_missing_covariates(self):
        query = "genotypePhenotypes?geneId=GeneA&tissueId=Brain&variantId=chr1:50"
        expected = self.phenotype(query)["pValue"]
        # Different order must preserve sample-identity alignment.
        self.store.close()
        self.write("covar.expression.tsv", [{"ID": "c1", "s5": 0, "s4": -1, "s3": 0, "s2": 1, "s1": 0}])
        self.assertAlmostEqual(self.phenotype(query)["pValue"], expected)
        self.store.close()
        self.write("covar.expression.tsv", [{"ID": "c1", "s5": 0, "s4": -1, "s3": 0, "s2": 1, "wrong": 0}])
        with self.assertLogs(self.app.logger, level="ERROR"):
            response = self.client.get("/api/v5/" + query)
        self.assertEqual(response.status_code, 503)
        self.assertIn("samples do not match", response.json["error"])
        self.store.close()
        (self.root / "covar.expression.tsv").unlink()
        with self.assertLogs(self.app.logger, level="ERROR"):
            self.assertEqual(self.client.get("/api/v5/" + query).status_code, 503)

    def test_pagination_gene_search_and_tissue_filters(self):
        result = self.get("genes?limit=2&offset=1")
        self.assertEqual(result["pagination"], {"total": 3, "limit": 2, "offset": 1})
        self.assertEqual(result["gene"][0]["geneId"], "GeneB")
        self.assertEqual(self.get("genes?query=geneb")["pagination"]["total"], 1)
        self.assertEqual(self.get("eqtl?geneId=GeneA&limit=1&offset=1")["eqtl"], [])
        self.assertEqual(len(self.get("topExpressedGene?tissueId=Brain&filterMtGene=true")["topExpressedGene"]), 1)
        self.assertEqual(self.client.get("/api/v5/xqtl?geneId=GeneA&modality=invalid").status_code, 400)

    def test_empty_and_singleton_clustering(self):
        result = self.get("medianGeneExpression?geneId=missing")
        self.assertEqual(result["medianGeneExpression"], [])
        self.assertEqual(result["clusters"], {"gene": "Not enough data", "tissue": "Not enough data"})
        single = self.get("medianGeneExpression?geneId=GeneA")
        self.assertEqual(single["clusters"]["gene"], "Not enough data")
        multiple = self.get("medianGeneExpression?geneId=GeneA,GeneB")
        self.assertTrue(multiple["clusters"]["gene"].endswith(";"))
        disabled = self.get("medianGeneExpression?geneId=GeneA,GeneB&cluster=false")
        self.assertEqual(disabled["clusters"]["gene"], "Not enough data")

    def test_threaded_cold_metadata_loads_only_once(self):
        from concurrent.futures import ThreadPoolExecutor
        read = pd.read_sql_query
        with patch("api.data_store.pd.read_sql_query", wraps=read) as mocked:
            with ThreadPoolExecutor(max_workers=4) as pool:
                frames = list(pool.map(lambda _: self.store.genes, range(8)))
        self.assertEqual(mocked.call_count, 1)
        self.assertTrue(all(frame is frames[0] for frame in frames))

    def test_archive_reuse_and_close(self):
        self.store.significant_associations("GeneA")
        archive = self.store._zip
        self.store.significant_associations("GeneA")
        self.assertIs(self.store._zip, archive)
        self.store.close()
        self.assertIsNone(archive.fp)

    def test_http_cache_gzip_conditional_requests_and_strict_json(self):
        self.app = create_app({"TESTING": True, "RESPONSE_CACHE_BYTES": 100000}, self.store)
        client = self.app.test_client()
        first = client.get("/api/v5/gene?geneId=GeneA", headers={"Accept-Encoding": "gzip"})
        compressed = client.get("/api/v5/metadata", headers={"Accept-Encoding": "gzip"})
        self.assertEqual(compressed.headers["Content-Encoding"], "gzip")
        self.assertIn("genomeAssembly", json.loads(gzip.decompress(compressed.data)))
        identity = client.get("/api/v5/metadata", headers={"Accept-Encoding": "gzip;q=0"})
        self.assertNotIn("Content-Encoding", identity.headers)
        self.assertEqual(identity.headers["ETag"], compressed.headers["ETag"])
        with patch.object(self.store, "resolve_gene", side_effect=AssertionError("Response must be cached")):
            cached = client.get("/api/v5/gene?geneId=GeneA")
            self.assertEqual(cached.status_code, 200)
            self.assertEqual(cached.headers["ETag"], first.headers["ETag"])
            conditional = client.get("/api/v5/gene?geneId=GeneA", headers={"If-None-Match": first.headers["ETag"]})
            self.assertEqual(conditional.status_code, 304)
            self.assertEqual(conditional.data, b"")
        with self.app.app_context():
            self.assertEqual(json.loads(self.app.json.dumps({"value": np.nan, "bool": np.bool_(True)})), {"value": None, "bool": True})


if __name__ == "__main__":
    unittest.main()
