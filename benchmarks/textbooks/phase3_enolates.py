"""Guided enolate and aldol checks, including targets drawn without geometry."""

import ast
import csv
from pathlib import Path

from rdkit import Chem

from panels import PANELS
from phase3_snapshot import snapshot
from run import guided


def run():
    for label in PANELS.values():
        path = Path(__file__).with_name(label + "-results.csv")
        with path.open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                if row["metric"] != "guided":
                    continue
                start, steps = ast.literal_eval(row["input"])
                operation = steps[-1][0]
                if operation not in ("aldol addition", "aldol dehydration", "enolate alkylation"):
                    continue
                expected = Chem.CanonSmiles(row["expected"])
                products = guided(start, steps)
                connectivity = Chem.CanonSmiles(expected, useChiral=False) in {
                    Chem.CanonSmiles(p, useChiral=False) for p in products
                }
                yield row["reference"], operation, row["input"], expected, connectivity, expected in products


if __name__ == "__main__":
    snapshot(__file__, run(), ["reference", "last_operation", "input", "expected"],
             ["connectivity", "as_drawn"])
