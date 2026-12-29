"""Portable v5 SQLite builders. Paths and the release inventory come from Snakemake."""

from contextlib import closing, contextmanager
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import zlib

import numpy as np

PHENOTYPE_FORMAT = "phenotypes-v2"
CATALOG_FORMAT = "catalog-v2"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


@contextmanager
def database(destination, release, format_id, sources, **metadata):
    """Publish a closed, checked database and bind it to the exact source bytes."""
    destination = Path(destination)
    sources = [Path(p) for p in sources]
    before = [p.stat() for p in sources]
    hashes = {p.name: sha256(p) for p in sources}
    if len(hashes) != len(sources):
        raise ValueError("Duplicate source basename")
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        staged = Path(tmp) / destination.name
        with closing(sqlite3.connect(staged)) as db, db:
            db.execute("CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
            yield db, metadata
            metadata.update(release=release, format=format_id, sources=hashes, builder_sha256=sha256(__file__))
            db.executemany("INSERT INTO metadata VALUES (?, ?)",
                           [(key, json.dumps(value, allow_nan=False)) for key, value in metadata.items()])
            db.execute("ANALYZE")
            if db.execute("PRAGMA quick_check").fetchall() != [("ok",)]:
                raise ValueError(f"SQLite integrity check failed: {destination}")
        for path, old in zip(sources, before):
            new = path.stat()
            if (old.st_ino, old.st_size, old.st_mtime_ns) != (new.st_ino, new.st_size, new.st_mtime_ns):
                raise RuntimeError(f"Source changed while indexing: {path}")
        staged.chmod(0o644)
        os.replace(staged, destination)


def records(path):
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Duplicate columns: {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Wrong width in {path} at row {reader.line_num}")
            yield row


def build_phenotypes(destination, release, tissue, modality, scale, bed, annotations, thresholds=None):
    if scale not in ("normalized", "tpm") or (scale == "tpm" and modality != "expression"):
        raise ValueError("Unsupported phenotype scale")
    if (scale == "normalized") != (thresholds is not None):
        raise ValueError("Only normalized matrices require thresholds")
    sources = [bed, annotations] + ([thresholds] if thresholds is not None else [])
    with database(destination, release, PHENOTYPE_FORMAT, sources, tissue=tissue, modality=modality,
                  scale=scale, encoding="float64-little-endian-zlib-v1") as (db, meta):
        db.execute("""CREATE TABLE phenotype (
            phenotype_id TEXT PRIMARY KEY, gene_id TEXT NOT NULL, chromosome TEXT NOT NULL,
            start INTEGER NOT NULL, end INTEGER NOT NULL, data BLOB NOT NULL) WITHOUT ROWID""")
        db.execute("CREATE TABLE threshold (gene_id TEXT PRIMARY KEY, value REAL) WITHOUT ROWID")
        flag = "normalized" if scale == "normalized" else "unnormalized"
        mapping = {}
        for row in records(annotations):
            pid = row["phenotype_id"]
            if (row["tissue"], row["modality"]) != (tissue, modality) or not pid.startswith(modality + "~"):
                raise ValueError(f"Incorrect annotation for {tissue} {modality}: {pid}")
            if row[flag] == "1":
                gene = row["gene_id"]
                if not gene or pid in mapping or pid.split("~", 1)[1].partition("__")[0] != gene:
                    raise ValueError(f"Invalid gene mapping: {pid}")
                mapping[pid] = (gene, row["chromosome"], int(row["start"]), int(row["end"]))
        if thresholds is not None:
            for row in records(thresholds):
                if row["tissue"] != tissue:
                    continue
                gene = row["gene_id"]
                if row["modality"] != modality or mapping[row["phenotype_id"]][0] != gene:
                    raise ValueError(f"Incorrect threshold mapping: {gene}")
                raw = row["pval_nominal_threshold"]
                value = None if raw.lower() in ("", "na", "nan") else float(raw)
                if value is not None and not 0 <= value <= 1:
                    raise ValueError(f"Invalid threshold for {gene}: {value}")
                db.execute("INSERT INTO threshold VALUES (?, ?)", (gene, value))
        with gzip.open(bed, "rt") as stream:
            header = next(stream).rstrip("\r\n").split("\t")
            samples = header[4:]
            if (header[:4] != ["#chr", "start", "end", "phenotype_id"] or not samples
                    or not all(samples) or len(set(samples)) != len(samples)):
                raise ValueError(f"Invalid BED header: {bed}")
            meta["samples"] = samples
            meta["rows"] = len(mapping)
            for line in stream:
                chrom, start, end, pid, *values = line.rstrip("\r\n").split("\t")
                gene, ref, left, right = mapping.pop(pid)
                if (chrom, int(start), int(end)) != (ref, left, right) or left < 0 or right <= left:
                    raise ValueError(f"Incorrect BED coordinates for {pid}")
                vector = np.asarray(values, dtype="<f8")
                if len(vector) != len(samples) or not np.isfinite(vector).all():
                    raise ValueError(f"Invalid phenotype vector for {pid}")
                db.execute("INSERT INTO phenotype VALUES (?, ?, ?, ?, ?, ?)",
                           (pid, gene, ref, left, right, zlib.compress(vector.tobytes(), 1)))
        if mapping:
            raise ValueError(f"{len(mapping)} annotated phenotypes absent from {bed}")
        db.execute("CREATE INDEX phenotype_gene ON phenotype(gene_id)")


def build_catalog(destination, release, genes, exons, tissues, status, top, independent):
    """Keep analysis distinct from the selected phenotype's modality in joint tests."""
    sources = [genes, exons, tissues, status, top, *independent.values()]
    with database(destination, release, CATALOG_FORMAT, sources, analyses=list(independent)) as (db, meta):
        db.execute("""CREATE TABLE gene (gene_id TEXT PRIMARY KEY, chromosome TEXT, start INTEGER,
            end INTEGER, strand TEXT, tss INTEGER, description TEXT, has_eqtl TEXT, has_twas TEXT)""")
        db.execute("""CREATE TABLE tissue (tissue TEXT PRIMARY KEY, name TEXT, site TEXT, color_hex TEXT,
            color_rgb TEXT, genotype_panel TEXT, sample_count INTEGER, expressed_gene_count INTEGER,
            egene_count INTEGER)""")
        db.execute("""CREATE TABLE exon (chromosome TEXT, start INTEGER, end INTEGER, strand TEXT,
            gene_id TEXT, transcript_id TEXT, exon_id TEXT, exon_number INTEGER, feature_type TEXT)""")
        db.execute("""CREATE TABLE top_expressed (tissue TEXT, gene_id TEXT, median REAL, chromosome TEXT,
            mt_gene TEXT, dataset_id TEXT, unit TEXT)""")
        # The wide grid has one row per gene/tissue, with compact status codes.
        columns = list(independent)
        if not all(name.isidentifier() for name in columns):
            raise ValueError("Expected analysis identifiers")
        fields = ", ".join(f'"{name}" INTEGER NOT NULL' for name in columns)
        db.execute(f"""CREATE TABLE gene_status (gene_id TEXT, tissue TEXT, {fields},
            PRIMARY KEY (gene_id, tissue)) WITHOUT ROWID""")
        labels = ["unavailable", "available", "tested", "significant"]
        meta["status_labels"] = labels
        codes = {label: i for i, label in enumerate(labels)}
        for table, source in [("gene", genes), ("tissue", tissues), ("exon", exons),
                              ("top_expressed", top), ("gene_status", status)]:
            names = [r[1] for r in db.execute(f"PRAGMA table_info({table})")]
            insert = f"INSERT INTO {table} VALUES ({','.join('?' for _ in names)})"
            for row in records(source):
                if table == "gene_status":
                    for name in columns:
                        row[name] = codes[row[name]]
                db.execute(insert, [row[name] for name in names])
        db.execute("CREATE INDEX exon_gene ON exon(gene_id)")
        db.execute("CREATE INDEX top_tissue ON top_expressed(tissue)")
        db.execute("""CREATE TABLE association (
            ordinal INTEGER PRIMARY KEY, analysis TEXT NOT NULL, tissue TEXT NOT NULL, modality TEXT NOT NULL,
            gene_id TEXT NOT NULL, phenotype_id TEXT NOT NULL, variant_id TEXT NOT NULL, chromosome TEXT,
            position INTEGER, ref TEXT, alt TEXT, af REAL, start_distance INTEGER, end_distance INTEGER,
            tss_distance INTEGER, num_var INTEGER, pval_nominal REAL, slope REAL, slope_se REAL,
            pval_beta REAL, rank INTEGER, log2_afc REAL)""")
        names = [r[1] for r in db.execute("PRAGMA table_info(association)")][2:]
        insert = "INSERT INTO association VALUES (NULL, ?, " + ",".join("?" for _ in names) + ")"
        counts = {}
        for analysis, source in independent.items():
            counts[analysis] = 0
            for row in records(source):
                if ((analysis != "cross_modality" and row["modality"] != analysis)
                        or not row["phenotype_id"].startswith(row["modality"] + "~")):
                    raise ValueError(f"Incorrect association modality in {source}")
                if analysis != "expression":
                    row["log2_afc"] = None
                values = [None if row[k] in ("", "NA", "NaN", "nan") else row[k] for k in names]
                db.execute(insert, [analysis, *values])
                counts[analysis] += 1
        meta["association_counts"] = counts
        db.execute("CREATE INDEX assoc_gene ON association(analysis, gene_id, ordinal)")
        db.execute("CREATE INDEX assoc_tissue ON association(analysis, gene_id, tissue, ordinal)")
        db.execute("CREATE INDEX assoc_modality ON association(analysis, gene_id, modality, ordinal)")
        meta["rows"] = {t: db.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
                        for t in ("gene", "tissue", "exon", "gene_status", "top_expressed", "association")}
