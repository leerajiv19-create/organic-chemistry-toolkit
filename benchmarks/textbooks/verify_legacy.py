"""Recheck the original panels without writing their historical snapshots."""

import csv
from pathlib import Path

from rdkit import Chem

import extension
import run


def compare(filename, rows):
    with Path(__file__).with_name(filename).open(encoding="utf8") as stream:
        previous = list(csv.reader(stream))[1:]
    matches = 0
    for old, row in zip(previous, rows, strict=True):
        if old[:-2] != list(map(str, row[:-2])):
            raise SystemExit(f"Changed probe: {old[:2]}")
        if row[-1] == "match":
            matches += 1
            continue
        if old[-1] != "match":
            continue
        # Preserve the original singleton score. Separately require that
        # added configurations still describe exactly the requested skeleton.
        if row[:2] != ["S263-264 26.1", "guided aldol then dehydration"]:
            raise SystemExit(f"Lost match: {row[:2]}")
        expected, actual = row[-3:-1]
        if not set(expected) <= set(actual) or {
            Chem.CanonSmiles(s, useChiral=False) for s in actual
        } != set(expected):
            raise SystemExit(f"Changed aldol connectivity: {row}")
        print(f"{row[2]}: singleton lost; expected drawing and sole connectivity retained")
    print(f"{filename}: {matches}/{len(rows)}")


if __name__ == "__main__":
    compare("results.csv", run.run())
    compare("extension.csv", extension.run())
