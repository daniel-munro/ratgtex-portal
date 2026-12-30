"""Refresh Jekyll's release metadata and sample counts."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path


def prepare(root):
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest["release"] != "v5" or manifest["schema_version"] != 1:
        raise ValueError("Expected a v5 release manifest")
    predictions = json.loads((Path(__file__).resolve().parents[1] / "_data/predictions.json").read_text())
    if predictions["models"] != manifest["release"]:
        raise ValueError("Prediction models do not match the site release")
    samples, = (item["path"] for item in manifest["files"] if item["kind"] == "samples")
    with (root / samples).open() as stream:
        counts = Counter(row["source_dataset"] for row in csv.DictReader(stream, delimiter="\t"))
    for tissue in manifest["tissues"]:
        if sum(counts[source] for source in tissue["source_datasets"]) != tissue["sample_count"]:
            raise ValueError(f"Source sample counts disagree for {tissue['tissue']}")
    return dict(
        version=manifest["release"], assembly=manifest["assembly"], panel=manifest["genotype_panel"],
        tissues=manifest["tissues"], sources=dict(counts),
        modalities=list(manifest["modalities"]), analyses=manifest["analyses"],
        has_mash=any(item["kind"] == "mash_leads" for item in manifest["files"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data/v5"))
    destination = Path(__file__).resolve().parents[1] / "_data/release.json"
    destination.write_text(json.dumps(prepare(parser.parse_args().data_dir), indent=2) + "\n")
