"""Read-only integration checks against the prepared RatGTEx v5 release."""
from collections import Counter
import json
import math
import os
from pathlib import Path
import re
import unittest

from api.app import create_app
from api.predictions import COHORT
from scripts.prepare_site import prepare


@unittest.skipUnless(os.environ.get("RATGTEX_DATA_DIR"), "set RATGTEX_DATA_DIR for v5 integration")
class V5Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = Path(os.environ["RATGTEX_DATA_DIR"])
        cls.app = create_app({"TESTING": True})
        cls.client = cls.app.test_client()
        cls.manifest = json.loads((cls.root / "manifest.json").read_text())

    @classmethod
    def tearDownClass(cls):
        cls.app.extensions["ratgtex_store"].close()

    def get(self, endpoint, **params):
        response = self.client.get("/api/v5/" + endpoint, query_string=params)
        self.assertEqual(response.status_code, 200, response.data[:200])
        return response.get_json()

    def test_release(self):
        info = self.get("metadata")
        self.assertEqual(info["dataRelease"], "v5")
        self.assertEqual(info["genotypeDatasetIds"], [self.manifest["genotype_panel"]])
        self.assertTrue(all(url.startswith("/api/v5/") for url in info["endpoints"]))
        self.assertFalse(any(rule.rule.startswith("/api/v4/") for rule in self.app.url_map.iter_rules()))
        self.assertIn("/api/v5/predictions", {rule.rule for rule in self.app.url_map.iter_rules()})
        tissues = self.get("tissueInfo")["tissueInfo"]
        self.assertEqual([t["tissueSiteDetailId"] for t in tissues], info["tissueIds"])
        inventory = self.get("phenotypes", geneId="Ifnlr1")
        self.assertEqual({(d["tissueSiteDetailId"], d["modality"], d["status"]) for d in inventory["datasets"]},
                         {(t["tissue"], m, "ready") for t in self.manifest["tissues"] for m in self.manifest["modalities"]})
        status = self.get("gene", geneId="ifnlr1")["gene"][0]["statusInTissue"]
        self.assertEqual(len(status), len(tissues))
        self.assertEqual(set(status[0]["modalities"]), set(self.manifest["analyses"]))

    def test_expression(self):
        query = dict(geneId="Zfp1007l2", tissueId="Brain")
        eqtl = self.get("eqtl", **query)["eqtl"][0]
        self.assertEqual(eqtl["analysis"], "expression")
        self.assertEqual(self.get("xqtl", **query)["xqtl"][0]["analysis"], "cross_modality")
        pairs = self.get("significantCisEqtls", **query)["significantCisEqtls"]
        pair = next(row for row in pairs if row["variantId"] == eqtl["variantId"])
        self.assertEqual(pair["pValue"], eqtl["pValue"])
        self.assertEqual(pair["slope"], pair["nes"])
        plot = self.get("genotypePhenotypes", **query, variantId=pair["variantId"])["genotypePhenotypes"][0]
        self.assertEqual(plot["phenotypeId"], "expression~Zfp1007l2")
        self.assertLess(abs(math.log10(plot["pValue"] / pair["pValue"])), .001)
        normalized = self.get("geneExpression", **query, expressionScale="normalized")["geneExpression"][0]
        self.assertEqual(plot["data"], normalized["data"])
        self.assertEqual(self.get("geneExpression", **query)["geneExpression"][0]["unit"], "TPM")

    def test_editing(self):
        query = dict(geneId="Smim17", tissueId="Brain", modality="RNA_editing")
        result = self.get("xqtl", **query, analysis="RNA_editing", limit=1)
        hit = result["xqtl"][0]
        self.assertEqual(hit["analysis"], "RNA_editing")
        self.assertTrue(hit["phenotypeId"].startswith("RNA_editing~Smim17__"))
        self.assertGreaterEqual(result["pagination"]["total"], 1)
        plot = self.get("genotypePhenotypes", **query, variantId=hit["variantId"],
                        phenotypeId=hit["phenotypeId"], includeSampleIds="true")
        row, = plot["genotypePhenotypes"]
        self.assertEqual(len(plot["sampleIds"]), len(row["data"]))
        self.assertLess(abs(math.log10(row["pValue"] / hit["pValue"])), .001)
        self.assertEqual(self.client.get("/api/v5/xqtl?geneId=Smim17&analysis=unknown").status_code, 400)

    def test_site_metadata(self):
        self.assertEqual(prepare(self.root), json.loads(Path("_data/release.json").read_text()))

    @unittest.skipUnless(os.environ.get("RATGTEX_SITE_DIR"), "set RATGTEX_SITE_DIR after Jekyll build")
    def test_rendered_downloads(self):
        page = (Path(os.environ["RATGTEX_SITE_DIR"]) / "download/index.html").read_text()
        links = re.findall(r'href="/data/v5/([^"]*)"', page)
        expected = [f["path"] for f in self.manifest["files"] if f["path"].startswith("downloads/")]
        self.assertEqual(Counter(links), Counter(expected))

        samples = (Path(os.environ["RATGTEX_SITE_DIR"]) / "about/samples/index.html").read_text()
        for kind in ("rats", "samples"):
            path, = (f["path"] for f in self.manifest["files"] if f["kind"] == kind)
            self.assertIn(f'id="{kind}-link" href="/data/v5/{path}"', samples)

    @unittest.skipUnless(os.environ.get("RATGTEX_SITE_DIR"), "set RATGTEX_SITE_DIR after Jekyll build")
    def test_rendered_modalities(self):
        site = Path(os.environ["RATGTEX_SITE_DIR"])
        gene = (site / "gene/index.html").read_text()
        dashboard = (site / "xqtl-dashboard/index.html").read_text()
        self.assertCountEqual(re.findall(r'data-mode="([^"]+)"', gene), self.manifest["analyses"])
        self.assertCountEqual(re.findall(r'name="modality" value="([^"]+)"', dashboard),
                              self.manifest["modalities"])
        predictions = (site / "predict/index.html").read_text()
        files = re.findall(r'href="/data/predict/(pred-[^"]+)"', predictions)
        version = self.manifest["release"]
        self.assertCountEqual(files, [
            f"pred-{COHORT}-{t['tissue']}-{m}.{version}.tsv.gz"
            for t in self.manifest["tissues"] for m in self.manifest["modalities"]
        ])
        self.assertIn(f'href="/data/predict/phenotype_stats.{COHORT}.{version}.tsv.gz"', predictions)
        self.assertIn(f'data-models="{version}"', predictions)
        archive = (site / "download/v4/index.html").read_text()
        modes = re.findall(r'/xqtl/xqtls_indep[.]([^.]+)[.]v4_', archive)
        self.assertCountEqual(modes, ["expression", "isoforms", "splicing", "alt_TSS",
                                      "alt_polyA", "stability", "cross_modality"])
