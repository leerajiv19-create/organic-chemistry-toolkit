"""Extract numeric peaks from local PubChem PUG-View Spectral Information JSON files."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from organic_chemistry_toolkit._pubchem_spectra import _spectra


def extract(folder, output):
    records = sorted(p for p in folder.glob("*.json") if p.stem.isdigit())
    if not records:
        raise ValueError("No CID.json records in this directory.")
    counts = Counter()
    compounds = set()
    peaks = 0
    with output.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        for path in records:
            record = json.loads(path.read_bytes())["Record"]
            if record["RecordNumber"] != int(path.stem):
                raise ValueError(f"Wrong compound in {path.name}")
            for entry in _spectra(record):
                rows = entry.pop("peaks")
                axes = entry.pop("axes")
                if not peaks:
                    writer.writerow([*entry, "x_unit", "x", "F1_ppm", "intensity"])
                compounds.add(entry["cid"])
                counts[entry["technique"]] += 1
                metadata = ["'" + v if isinstance(v, str) and v.startswith(("=", "@", "+", "-")) else v
                            for v in entry.values()]
                for row in rows:
                    writer.writerow([*metadata, axes[0], row[0], row[1] if "F1 ppm" in axes else "",
                                     row[-1] if "Intensity" in axes else ""])
                    peaks += 1
    print(len(records), "records;", len(compounds), "CIDs with numeric data;",
          sum(counts.values()), "lists;", peaks, "peaks")
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.folder, args.output)
