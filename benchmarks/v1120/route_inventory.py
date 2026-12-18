"""Post-key inventory sensitivity, separate from the single-stock blind350 score.

The guided checks compare structural transformations, not literal reagent
choices. The autonomous runs receive no suggested steps or intermediates.
"""

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit

_FIRST = Path(__file__).parent / "blind350" / "first.json"
_METHYL = "C[Mg]Br"
_PHENYL = "c1ccccc1[Mg]Br"
_CHAIN = [
    ("carboxylic acid reduction", "CCCCO"),
    ("PBr3 alcohol substitution", "CCCCBr"),
    ("halide to nitrile", "CCCCC#N"),
]
_CYCLE = [
    ("PCC secondary alcohol oxidation", "O=C1CCCC1"),
    ("Grignard addition", "CC1(O)CCCC1", _METHYL),
]
_CASES = {
    "17-47e": [("alcohol dehydration", "C=Cc1ccccc1"), ("alkene hydrogenation", "CCc1ccccc1")],
    "17-49c": _CYCLE,
    "17-49d": _CYCLE + [
        ("alcohol dehydration", "CC1=CCCC1"),
        ("internal alkene hydroboration", "C[C@H]1[C@H](O)CCC1|C[C@@H]1[C@@H](O)CCC1"),
    ],
    "19-64a": [
        ("Grignard addition", "CC1(O)CCCCC1", _METHYL),
        ("alcohol dehydration", "CC1=CCCCC1"),
    ],
    "19-64b": [
        ("Grignard addition", "OC1(c2ccccc2)CCCCC1", _PHENYL),
        ("alcohol dehydration", "C1=C(c2ccccc2)CCCC1"),
        ("internal alkene hydroboration", "O[C@@H]1CCCC[C@H]1c1ccccc1|O[C@H]1CCCC[C@@H]1c1ccccc1"),
        ("PCC secondary alcohol oxidation", "O=[C]1CCCC[C@H]1c1ccccc1|O=[C]1CCCC[C@@H]1c1ccccc1"),
    ],
    "21-52f": _CHAIN + [
        ("nitrile hydrolysis", "CCCCC(=O)O"),
        ("acid chloride formation", "CCCCC(=O)Cl"),
        ("acid chloride aminolysis", "CCCCC(=O)NC", "CN"),
    ],
    "21-52g": _CHAIN + [("Grignard nitrile addition", "CCCCC(=O)C", _METHYL)],
    "21-52h": [
        ("acid chloride formation", "CCCC(=O)Cl"),
        ("Friedel-Crafts acylation", "CCCC(=O)c1ccccc1", "c1ccccc1"),
        ("Wolff-Kishner reduction", "CCCCc1ccccc1"),
    ],
}


def guided(start, steps):
    current = {Chem.CanonSmiles(start)}
    for name, expected, *partners in steps:
        required = {Chem.CanonSmiles(s) for s in expected.split("|")}
        reached = set()
        for s in current:
            inputs = [s, *partners]
            if name == "Friedel-Crafts acylation":
                inputs.reverse()
            result = kit.reaction_outcomes(inputs[0], name, *inputs[1:])
            reached.update(p for group in result["outcomes"] for p in group)
        if not required <= reached:
            return name, sorted(required - reached)
        current = required
    return None


def autonomous(start, target, stock, limit):
    plan = kit.plan_retrosynthesis(target, stock, required_start=start, stock_only=True,
                                   max_steps=limit, max_nodes=30, top=2, show=False)
    if not plan["found"]:
        return []
    paths = []
    for _, steps in plan["steps"].groupby("route"):
        available = set(map(Chem.CanonSmiles, stock))
        for row in steps.itertuples():
            assert row.check == "exact_match" and set(row.inputs) <= available
            assert row.product == row.forward_product
            available.add(row.product)
        assert Chem.CanonSmiles(target) in available
        paths.append(steps.reaction.tolist())
    return paths


def carbon_audit():
    """Repeat both selected panels with identical limits and an extra provenance gate."""
    total = hits = 0
    for folder in ("blind350", "blind350_supplement"):
        root = _FIRST.parent.parent / folder
        questions = json.loads((root / "first.json").read_bytes())["requests"]
        with (root / "first_scores.csv").open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                if (not row["route"] or row.get("quarantine") or row.get("unresolved") == "True"
                        or row.get("state", "selected") != "selected"):
                    continue
                case = row["case"]
                _, _, start, target = questions[case]
                result = kit.plan_retrosynthesis(target, [start], required_start=start, carbon_stock=True,
                                                 stock_only=True, max_nodes=30, max_steps=4, top=2, show=False)
                total += 1
                if result["found"]:
                    assert not result["routes"].outside_stock.any()
                    assert set(result["steps"].check) == {"exact_match"}
                    for _, steps in result["steps"].groupby("route"):
                        available = {Chem.CanonSmiles(start)}
                        for step in steps.itertuples():
                            assert set(step.inputs) <= available and step.forward_product == step.product
                            available.add(step.product)
                        assert Chem.CanonSmiles(target) in available
                    hits += 1
                print(case, bool(result["found"]), "limited", result["limited"])
    assert total == 30
    print("Exact structural replay with full target-carbon tracing:", hits, "/", total)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--carbon-audit", action="store_true")
    if cli.parse_args().carbon_audit:
        carbon_audit()
        raise SystemExit
    questions = json.loads(_FIRST.read_bytes())["requests"]
    for case, steps in _CASES.items():
        start, frozen = questions[case][2:]
        target = "CCCCC(=O)C" if case == "21-52g" else frozen
        inventory = [start, *(step[2] for step in steps if len(step) == 3)]
        print(case, json.dumps({
            "inventory": inventory, "target": target, "frozen": frozen, "guided_miss": guided(start, steps),
            "four_steps": autonomous(start, target, inventory, 4),
            "six_steps": autonomous(start, target, inventory, 6) if len(steps) > 4 else None,
        }))
