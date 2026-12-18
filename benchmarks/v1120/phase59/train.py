"""Rebuild the private ligand ranking and held-out audit from pinned Data File S1."""

import argparse
import hashlib
import itertools
import json
import statistics
import urllib.request
from pathlib import Path

import openpyxl


_HERE = Path(__file__).resolve().parent
_RAW = _HERE.parents[2] / "build/phase59/aap9112_Data_File_S1.xlsx"
_URL = ("https://raw.githubusercontent.com/rxn4chemistry/rxn_yields/"
        "d9e6b87ce1b881978490d68bfc00021e3b48127a/data/Suzuki-Miyaura/" + _RAW.name)
_SHA = "a869e020ba31bd5676c67a4791c3b7384711b5216de6af444b8cd0a24c284640"
_TRAIN = set(itertools.product(("1a", "1b", "1c", "1d"), ("2a", "2b", "2c")))
_TEST = set(itertools.product(("1e", "1f", "1g"), ("2d",)))


def _load(download):
    if download and not _RAW.exists():
        _RAW.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(_URL, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != _SHA:
            raise ValueError("Unexpected download digest")
        _RAW.write_bytes(data)
    if hashlib.sha256(_RAW.read_bytes()).hexdigest() != _SHA:
        raise ValueError("Unexpected local workbook digest")
    book = openpyxl.load_workbook(_RAW, read_only=True, data_only=True)
    panels = {}
    try:
        rows = book["Sheet1"].values
        header = next(rows)
        for row in rows:
            fields = dict(zip(header, row))
            solvent = fields["Solvent_1_Short_Hand"]
            if solvent in {"THF_V2", "MeOH/H2O_V2 9:1"}:
                continue
            pair = tuple(fields[key].split(",")[0] for key in ("Reactant_1_Short_Hand", "Reactant_2_Name"))
            context = (solvent, fields["Reagent_1_Short_Hand"])
            panel = panels.setdefault((pair, context), {})
            ligand = fields["Ligand_Short_Hand"].strip()
            if ligand in panel:
                raise ValueError("Duplicate ligand in panel")
            panel[ligand] = fields["Product_Yield_PCT_Area_UV"]
    finally:
        book.close()
    return panels


def _fit(panels, ligands):
    # Two points per win, one per tie. Pool within-panel comparisons only.
    scores = dict.fromkeys(ligands, 0)
    for panel in panels:
        for a, b in itertools.combinations(ligands, 2):
            delta = (panel[a] > panel[b]) - (panel[a] < panel[b])
            scores[a] += 1 + delta
            scores[b] += 1 - delta
    return tuple(scores.values())


def _evaluate(panel, scores):
    # Expected top pick under uniform breaking of a model tie.
    best = [panel[k] for k in panel if scores[k] == max(scores.values())]
    points = []
    for a, b in itertools.combinations(panel, 2):
        if panel[a] != panel[b]:
            diff = (scores[a] - scores[b]) * (panel[a] - panel[b])
            points.append(0.5 if diff == 0 else float(diff > 0))
    return (statistics.mean(points) if points else None,
            best.count(max(panel.values())) / len(best),
            max(panel.values()) - statistics.mean(best))


def _summary(records):
    return {name: round(statistics.mean(x for x in values if x is not None), 6)
            for name, values in zip(("concordance", "top_hit", "uv_gap"), zip(*records))}


def _run(download, weights):
    panels = _load(download)
    train = {(p, c): v for (p, c), v in panels.items() if p in _TRAIN}
    test = {(p, c): v for (p, c), v in panels.items() if p in _TEST}
    ligands = tuple(sorted(next(iter(train.values()))))
    contexts = sorted({c for _, c in train})
    assert len(ligands) == 12 and all(set(v) == set(ligands) for v in panels.values())
    assert len(contexts) == 32 and set(train) == set(itertools.product(_TRAIN, contexts))
    assert len(test) == 80 and len(panels) == len(train) + len(test)
    assert {p for p, _ in test} == _TEST and {c for _, c in test} <= set(contexts)
    assert not set(itertools.chain(*_TRAIN)).intersection(itertools.chain(*_TEST))
    model = {c: _fit((train[p, c] for p in sorted(_TRAIN)), ligands) for c in contexts}
    pooled = _fit(train.values(), ligands)
    if weights:
        print(f"_LIGANDS = {ligands!r}\n_POINTS = {{")
        for key, values in model.items():
            print(f"    {key!r}: {values!r},")
        print("}")
        return

    from organic_chemistry_toolkit._experimental_rank import _LIGANDS, _POINTS

    if (_LIGANDS, _POINTS) != (ligands, model):
        raise ValueError("Installed ranker differs from training; inspect --weights")
    report = {"url": _URL, "sha256": _SHA, "train_pairs": sorted(_TRAIN),
              "train_panels": len(train), "test_panels": len(test)}
    for name, lookup in (("context", model), ("pooled", dict.fromkeys(contexts, pooled)),
                         ("uniform", dict.fromkeys(contexts, (0,) * len(ligands)))):
        results = [(p, _evaluate(v, dict(zip(ligands, lookup[c])))) for (p, c), v in test.items()]
        report[name] = {"all": _summary([r for _, r in results])}
        for pair in sorted(_TEST):
            group = [r for p, r in results if p == pair]
            report[name]["+".join(pair)] = {"panels": len(group), **_summary(group)}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--weights", action="store_true")
    args = parser.parse_args()
    _run(args.download, args.weights)
