"""Check indexed vectors and group thresholds against released nominal leads."""

from contextlib import closing
import json
import math
from pathlib import Path
import sqlite3
import zlib

import numpy as np
import pandas as pd
import pysam

from .association import CovariateModel
from .prepare_release import PHENOTYPE_FORMAT


def dosage(record, sample):
    gt = record.samples[sample]["GT"]
    if len(gt) != 2 or any(allele not in (0, 1) for allele in gt):
        return np.nan
    return sum(gt)


def validate_dataset(index, covariates, cohort, vcf, summary, release, tissue, modality,
                     mapping, count=12, tolerance=.001):
    if count < 1 or not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Invalid validation sample size or tolerance")
    candidates = summary.loc[(summary.tissue == tissue) & (summary.pval_nominal > 0)]
    if candidates.empty:
        raise ValueError(f"No positive lead p-values for {tissue} {modality}")
    chosen = pd.concat([candidates.nsmallest(2, "pval_nominal"),
                        candidates.nlargest(2, "pval_nominal"),
                        candidates.sample(n=min(count, len(candidates)), random_state=7301)])
    chosen = chosen.drop_duplicates(["phenotype_id", "variant_id"]).head(count)
    model = CovariateModel.from_frame(pd.read_csv(covariates, sep="\t", index_col=0).T)
    rats = Path(cohort).read_text().splitlines()
    if len(set(rats)) != len(rats) or not set(model.samples) <= set(rats) <= set(vcf.header.samples):
        raise ValueError(f"Invalid mapping cohort for {tissue} {modality}")
    failures, deltas = [], []
    with closing(sqlite3.connect(Path(index).resolve().as_uri() + "?mode=ro", uri=True)) as db:
        meta = {k: json.loads(v) for k, v in db.execute("SELECT key,value FROM metadata")}
        if (meta["format"], meta["release"], meta["tissue"], meta["modality"], meta["scale"]) != (
                PHENOTYPE_FORMAT, release, tissue, modality, "normalized"):
            raise ValueError(f"Unexpected index metadata in {index}")
        samples = meta["samples"]
        if set(samples) != set(model.samples) or len(set(samples)) != len(samples):
            raise ValueError(f"Covariate samples differ from {index}")
        order = [samples.index(s) for s in model.samples]
        for lead in chosen.itertuples():
            chrom, position = lead.variant_id.split(":")
            pos = int(position)
            locus, start, end, blob, threshold = db.execute(
                """SELECT chromosome, start, end, data, value FROM phenotype JOIN threshold USING(gene_id)
                   WHERE gene_id=? AND phenotype_id=?""", (lead.gene_id, lead.phenotype_id)).fetchone()
            if not (threshold == lead.pval_nominal_threshold or
                    (threshold is None and pd.isna(lead.pval_nominal_threshold))):
                raise ValueError(f"Incorrect group threshold for {lead.gene_id}")
            records = [r for r in vcf.fetch(chrom, pos - 1, pos) if r.pos == pos]
            if len(records) != 1 or records[0].alleles != (lead.ref, lead.alt):
                raise ValueError(f"Variant absent, ambiguous or allele mismatch: {lead.variant_id}")
            calls = {s: dosage(records[0], s) for s in rats}
            called = np.array([g for g in calls.values() if np.isfinite(g)])
            mac = min(called.sum(), 2 * len(called) - called.sum())
            window = mapping["cis_window_bp"]
            if locus != chrom or not start + 1 - window <= pos <= end + window:
                raise ValueError(f"Lead outside cis window: {lead.variant_id}")
            if not len(called) or mac < mapping["min_mac"] or mac / (2 * len(called)) < mapping["min_maf"]:
                raise ValueError(f"Lead below tissue mapping filters: {lead.variant_id}")
            vector = np.frombuffer(zlib.decompress(blob), dtype="<f8")[order]
            result = model.test(vector, [calls[s] for s in model.samples])[0]
            p = result["pValue"]
            delta = abs(math.log10(p) - math.log10(lead.pval_nominal)) if p and p > 0 else None
            if delta is not None:
                deltas.append(delta)
            if delta is None or delta > tolerance:
                failures.append(dict(phenotype_id=lead.phenotype_id, variant_id=lead.variant_id,
                                     expected=lead.pval_nominal, computed=p, status=result["associationStatus"]))
    return dict(tissue=tissue, modality=modality, tested=len(chosen),
                max_abs_log10_p_delta=max(deltas, default=None), failures=failures)


def validate_modality(indexes, covariates, cohorts, vcf_path, leads, release, tissues,
                      modality, mapping, count, tolerance):
    summary = pd.read_csv(leads, sep="\t", float_precision="round_trip",
                          usecols=["tissue", "phenotype_id", "gene_id", "variant_id", "ref", "alt",
                                   "pval_nominal_threshold", "pval_nominal"])
    with pysam.VariantFile(vcf_path) as vcf:
        return [validate_dataset(index, covar, cohort, vcf, summary, release, tissue, modality,
                                 mapping, count, tolerance)
                for tissue, index, covar, cohort in zip(tissues, indexes, covariates, cohorts, strict=True)]
