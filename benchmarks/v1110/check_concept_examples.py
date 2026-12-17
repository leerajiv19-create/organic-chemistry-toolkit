"""Check practice answers against matched manual records and the offline solver."""

import ast
from collections import Counter
import csv
from pathlib import Path
from string import ascii_uppercase

from rdkit import Chem

from organic_chemistry_toolkit._concept_examples import _CONCEPTS, _solve


def _archive():
    folder = Path(__file__).resolve().parents[1] / "textbooks"
    records = {}
    for panel in ("phase2", "chapters7-12", "chapters13-18-audited", "chapters19-21-final",
                  "chapters22-24-final", "chapters31-33", "chapters34-36-audited",
                  "chapters37-39-ordered"):
        with (folder / f"{panel}-results.csv").open(encoding="utf8", newline="") as stream:
            for row in csv.DictReader(stream):
                if row["status"] == "match":
                    source = "Clayden " + row["reference"].split()[-1]
                    records[source, row["metric"], row["input"]] = row["expected"]
    return records


def _reference(q, records):
    kind = q.kind
    if kind == "acidity":
        # The original probe checks strictly increasing pKa in its input order.
        orders = [ast.literal_eval(data) for (source, metric, data), answer in records.items()
                  if source == q.source and metric == "acid order" and answer == "True"]
        order, = [xs for xs in orders if Counter(xs) == Counter(q.structures)]
        return " > ".join(ascii_uppercase[q.structures.index(s)] for s in order)
    if kind == "basicity":
        # A binary inference only: dominant protonated vs neutral at the same pH.
        charges = [Chem.GetFormalCharge(Chem.MolFromSmiles(records[q.source, "dominant", repr((s, 5.5))]))
                   for s in q.structures]
        assert sorted(charges) == [0, 1], q
        return "A > B" if charges[0] else "B > A"
    s, = q.structures
    if kind in ("charge7", "charge12"):
        state = records[q.source, "dominant", repr((s, int(kind[6:])))]
        return str(Chem.GetFormalCharge(Chem.MolFromSmiles(state)))
    metric = {"base_sites": "base sites", "resonance": "resonance count",
              "conjugation": "conjugated spans", "cip": "CIP", "isomers": "isomer count",
              "pairs": "enantiomer pairs", "carbons": "carbon signals"}.get(kind, kind)
    expected = records[q.source, metric, s]
    if kind == "meso":
        return {"True": "yes", "False": "no"}[expected]
    if kind == "cip":
        return ", ".join(label for _, label in ast.literal_eval(expected))
    if kind in ("hybridization", "lone_pairs", "base_sites", "conjugation", "integrals"):
        return ", ".join(str(x).lower() for x in ast.literal_eval(expected))
    return expected


def check():
    records = _archive()
    assert 60 <= len(_CONCEPTS) <= 75
    assert len({q.prompt for q in _CONCEPTS}) == len(_CONCEPTS)
    assert len({q.structures for q in _CONCEPTS}) == len(_CONCEPTS)
    for q in _CONCEPTS:
        assert q.difficulty in ("Introductory", "Intermediate", "Advanced"), q
        answer = _reference(q, records)
        assert answer == q.expected, (q, "archive", answer)
        live = _solve(q.kind, q.structures)
        assert live == q.expected, (q, "live", live)
    print(f"{len(_CONCEPTS)} concepts matched archive and live calculations; "
          f"{len({q.source for q in _CONCEPTS})} numbered problems, "
          f"{len({q.kind for q in _CONCEPTS})} calculation kinds.")


if __name__ == "__main__":
    check()
