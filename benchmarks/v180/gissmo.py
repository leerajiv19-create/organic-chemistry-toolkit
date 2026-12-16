"""Check model conservation; this does not score experimental accuracy."""

import argparse
from collections import Counter
import csv
from pathlib import Path

import numpy as np

from organic_chemistry_toolkit._aromatic_nmr import _transitions
from organic_chemistry_toolkit._spin_lab import _gissmo


def audit(folder, output):
    stats = Counter()
    entries = set()
    with output.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["File", "Name", "Spins", "Result"])
        for path in sorted(folder.glob("*_simulation_*.xml")):
            try:
                name, shifts, pairs = _gissmo(path)
            except ValueError as exc:
                stats[str(exc)] += 1
                writer.writerow([path.name, "", "", str(exc)])
                continue
            entries.add(path.stem.split("_simulation_")[0])
            for field in (100, 400, 600):
                lines = _transitions(shifts, pairs, field)
                assert np.isclose(sum(w for x, w in lines), len(shifts))
                assert abs(sum(x*w for x, w in lines) - sum(shifts)) < 1e-5
            stats["passed"] += 1
            writer.writerow([path.name, "'" + name if name.startswith(("=", "+", "-", "@")) else name,
                             len(shifts), "area and first moment pass"])
    print(stats, len(entries), "distinct entries simulated")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    audit(args.folder, args.output)
