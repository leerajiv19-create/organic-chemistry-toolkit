"""Compare guided Wittig geometry with reagent prediction on active textbook inputs."""

import ast
import csv
from pathlib import Path

from rdkit import Chem
import organic_chemistry_toolkit as k
from panels import PANELS
from phase3_snapshot import snapshot
from run import guided


def cases():
    for batch in ("chapters25-27", "chapters28-30", "chapters40-42"):
        path = Path(__file__).with_name(PANELS[batch] + "-results.csv")
        with path.open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                if row["metric"] == "guided":
                    start, steps = ast.literal_eval(row["input"])
                    if steps[-1][0] == "Wittig reaction":
                        yield row, start, steps


def run():
    for row, start, steps in cases():
        expected = Chem.CanonSmiles(row["expected"])
        products = guided(start, steps)
        # 41.7 includes a preceding oxidation. Require a unique intermediate.
        aldehyde, = guided(start, steps[:-1])
        report = k.predict_reaction(aldehyde, "Wittig", second=steps[-1][1])
        candidates = {s for group in report["candidates"].products for s in group}
        connectivity = Chem.CanonSmiles(expected, useChiral=False) in {
            Chem.CanonSmiles(s, useChiral=False) for s in products
        }
        yield (row["reference"], row["input"], expected, connectivity, expected in products,
               expected in candidates, expected in (report["favored"] or ()))


if __name__ == "__main__":
    snapshot(__file__, run(), ["reference", "input", "expected"],
             ["guided_connectivity", "guided_exact", "exact_candidate", "unique_favored"])
