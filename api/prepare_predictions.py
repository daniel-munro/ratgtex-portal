"""Build per-tissue and modality ZIP indexes from RNA prediction downloads."""
import argparse
import gzip
import json
from itertools import product
import os
from pathlib import Path
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile

from .data_store import DataStore
from .predictions import RFID_MEMBER, archive_path, download_dir, gene_member, matrix_stem, panel_dir, validate_models


def build_index(source, destination, *, modality, inventory=None):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=destination.parent, prefix=".prediction-", delete=False) as temporary:
        staged = Path(temporary.name)
    try:
        with (
            gzip.open(source, "rb") as handle,
            tempfile.TemporaryFile(dir=destination.parent) as spool,
            ZipFile(staged, "w", ZIP_DEFLATED) as archive,
        ):
            header = handle.readline().rstrip(b"\r\n").split(b"\t")
            if header[0] != b"phenotype_id" or len(header) < 2:
                raise ValueError(f"{source}: expected phenotype_id followed by RFID columns")
            rfids = header[1:]
            if any(not rfid for rfid in rfids) or len(set(rfids)) != len(rfids):
                raise ValueError(f"{source}: empty or duplicate RFID columns")
            archive.writestr(RFID_MEMBER, b"\t".join(rfids) + b"\n")
            offsets = {}
            phenotypes = set()
            # A gene's rows can be interleaved. Keep offsets in RAM and stage
            # only this matrix on disk, preserving the original score strings.
            for number, line in enumerate(handle, start=2):
                phenotype = line.partition(b"\t")[0]
                prefix, sep, identifier = phenotype.decode().partition("~")
                if not sep or prefix != modality:
                    raise ValueError(f"Invalid {modality} ID at row {number}")
                gene = identifier.partition("__")[0]
                if not gene or line.count(b"\t") != len(rfids) or phenotype in phenotypes:
                    raise ValueError(f"{source}: invalid width, empty gene or duplicate phenotype at row {number}")
                phenotypes.add(phenotype)
                offsets.setdefault(gene, []).append(spool.tell())
                spool.write(line)
            for gene, positions in offsets.items():
                with archive.open(gene_member(gene), "w") as member:
                    for offset in positions:
                        spool.seek(offset)
                        member.write(spool.readline())
        staged.chmod(0o644)
        staged.replace(destination)
        if inventory is not None:
            Path(inventory).write_bytes(b"".join(pid + b"\n" for pid in sorted(phenotypes)))
        return len(phenotypes)
    finally:
        staged.unlink(missing_ok=True)


def main():
    repo = Path(__file__).resolve().parents[1]
    inventory = json.loads((repo / "_data/release.json").read_text())
    validate_models(inventory["version"])
    tissues = [row["tissue"] for row in inventory["tissues"]]
    modalities = inventory["modalities"]
    parser = argparse.ArgumentParser(description=__doc__)
    release = Path(os.environ.get("RATGTEX_DATA_DIR", repo / "data" / DataStore.release))
    parser.add_argument("--source-dir", type=Path, default=download_dir(release))
    parser.add_argument("--output-dir", type=Path,
                        default=os.environ.get("RATGTEX_PREDICTION_DIR", panel_dir(release) / "api"))
    parser.add_argument("--tissues", nargs="+", choices=tissues)
    parser.add_argument("--modalities", nargs="+", choices=modalities)
    args = parser.parse_args()
    for tissue, modality in product(args.tissues or tissues, args.modalities or modalities):
        source = args.source_dir / f"{matrix_stem(tissue, modality)}.tsv.gz"
        destination = archive_path(args.output_dir, tissue, modality)
        count = build_index(source, destination, modality=modality)
        print(f"{destination}: {count:,} rows, {destination.stat().st_size:,} bytes", flush=True)


if __name__ == "__main__":
    main()
