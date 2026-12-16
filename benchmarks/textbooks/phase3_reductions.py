"""Separate ketone reduction connectivity and exact inclusion on the original inputs."""

import ast
import csv
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as k
from panels import PANELS
from phase2 import measure
from phase3_snapshot import snapshot
from run import guided


def run():
    for batch in ("chapters31-33", "chapters40-42"):
        path = Path(__file__).with_name(PANELS[batch] + "-results.csv")
        with path.open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                metric = row["metric"]
                if metric not in ("candidate", "guided"):
                    continue
                inputs = ast.literal_eval(row["input"])
                if metric == "candidate":
                    if inputs[1] != "NaBH4":
                        continue
                elif inputs[1][-1][0] not in ("NaBH4 ketone reduction", "carbonyl reduction"):
                    continue
                target = Chem.CanonSmiles(row["expected"])
                products = measure(metric, inputs)
                connectivity = Chem.CanonSmiles(target, useChiral=False) in {
                    Chem.CanonSmiles(s, useChiral=False) for s in products
                }
                yield row["reference"], metric, row["input"], target, connectivity, target in products


def verify_replay(rows):
    """Separate formal NaBH4 probe; it does not reproduce every manual reagent."""
    # In baseline order. Derived from the drawn configurations, H arriving
    # toward the viewer. Only 32.3 and 33.8 test a unique preference.
    faces = ["Si", "Si", "Si", "Re", "Re", "Si", "Si"]
    if len(rows) != len(faces):
        raise SystemExit("Audit face assignments before changing the reduction panel.")
    for (ref, metric, raw, target, *_), face in zip(rows, faces):
        start, operation, *_ = ast.literal_eval(raw)
        if metric == "guided":
            start, = guided(start, operation[:-1])
        report = k.generate_mechanism(start, "NaBH4", enumerate_faces=True, show=False)
        table = report["candidates"]
        matches = table[table.hydride_face == face]
        if len(matches) != 1 or matches.iloc[0].products != (target,):
            raise SystemExit(f"{ref}: expected {face} candidate missing")
        if metric == "candidate" and matches.iloc[0]["rank"] != "favored":
            raise SystemExit(f"{ref}: expected favored face missing")
        if ref.endswith("41.7") and report["status"] != "unranked":
            raise SystemExit("41.7: achiral conditions cannot select the CBS enantiomer")
        steps = report["steps"]
        if steps.empty:
            raise SystemExit(f"{ref}: missing replay")
        path = steps[steps.path == matches.index[0] + 1]
        if (len(path) != 2 or not path.verified.all() or
                target not in Chem.CanonSmiles(path.iloc[-1].after).split(".")):
            raise SystemExit(f"{ref}: {face} replay failed")
    print("Supplemental formal hydride endpoints: 7/7; directed preferences: 2/2")


if __name__ == "__main__":
    rows = list(run())
    snapshot(__file__, rows, ["reference", "metric", "input", "expected"],
             ["connectivity", "exact_inclusion"])
    verify_replay(rows)
