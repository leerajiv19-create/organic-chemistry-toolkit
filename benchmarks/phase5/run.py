"""Offline, stock-only autonomous search and independent displayed-route audit."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit


HERE = Path(__file__).resolve().parent
BASE = HERE / "baseline.csv"
INPUTS = ("case", "target", "stock", "max_steps", "max_nodes")


def cases():
    source = HERE.parent / "chemistry_steps" / "cases.txt"
    endpoints = {}
    for line in source.read_text(encoding="utf-8").splitlines():
        if line.startswith("0|"):
            _, label, _, stock, operation, target = line.split("|")
            if label.endswith("-endpoint"):
                if operation != "?8" or label in endpoints:
                    raise ValueError(label)
                endpoints[label] = (target, stock, 8, 500)
    for number in range(1, 7):
        yield f"CS-{number}", *endpoints[f"{number}-endpoint"]

    # Same structural inputs and budgets as the three original benchmark runners.
    yield "C722a", "O=C(OCc1ccccc1)c1ccccc1", "OCc1ccccc1,O=C(Cl)c1ccccc1", 3, 100
    yield "C722b", "Cc1cccc(C)c1NC(=O)c1ccc([N+](=O)[O-])cc1", "Cc1cccc(C)c1N,O=C(Cl)c1ccc([N+](=O)[O-])cc1", 3, 100
    yield "C723", "CC(=O)Nc1ccc(O)cc1", "Nc1ccc(O)cc1,CC(=O)Cl", 3, 100
    yield "S291-28.1", "CC(C)Nc1ccccc1", "CC(C)=O,Nc1ccccc1", 3, 100
    yield "S292-28.1", "COc1ccc(COC(C)(C)C)cc1", "COc1ccc(CCl)cc1,CC(C)(C)O", 3, 100
    yield "CHMB41-18a", "c1ccccc1/C=C/CC1CCCCC1", "C#Cc1ccccc1,BrCC1CCCCC1", 3, 100
    yield "CHMB41-18b", "CCOCCc1ccccc1", "C=Cc1ccccc1,CCBr", 3, 100
    yield "CHMB42-2013-Q15", "O=C(O)c1ccc([N+](=O)[O-])cc1", "c1ccccc1", 5, 150
    yield "CHMB42-2025-Q4", "Oc1cccc(Br)c1", "c1ccccc1", 5, 150
    yield "convergent", "CCOC(C)=O", "CCBr,CC#N", 3, 50
    yield "shared", "CCOC(C)=O", "CCBr", 3, 50
    yield "protection-alcohol", "CC(O)CCO", "O=CCCO,C[Mg]Br", 3, 50
    yield "protection-carbonyl", "CC(O)CC=O", "CC(=O)CC=O", 3, 50


def challenges():
    # Freeze the registry inputs by exercise ID, never the reaction lists.
    # Last two fields: forward depth and whether all target carbons must trace to stock.
    yield "registry-3", "CCC(=C)CC=O", "CCC(=O)CC=O", 3, 500, 1, False
    yield "registry-9", "CC(=O)CCC=CCCC(C)C", "CC(=O)CCCO,CC(C)CC[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1", 4, 500, 1, True
    yield "registry-16", "CC1CCCC(=O)O1", "O=CCCCBr", 6, 500, 1, False
    yield "registry-17", "O=C1C=CC(C(=O)O)CC1", "O=C1C=CCCC1", 5, 500, 1, False
    yield "registry-37", "CC(=O)CCCCCOC(=O)c1ccccc1", "CC(=O)CCCCC(=O)OC", 4, 500, 1, False
    yield "registry-41", "CC(=O)CCCCO", "CC(O)CCCCO", 3, 500, 1, True
    yield "keto-ester", "CC(=O)CCCCCO", "CC(=O)CCCCC(=O)OC", 3, 500, 1, True
    yield "halo-aldehyde", "CC(O)CCCC=O", "O=CCCCBr,CC=O", 4, 500, 1, True
    yield "amide", "CC(=O)NCC", "CCOC(C)=O,CCBr", 2, 500, 2, True
    yield "beta-keto-ester", "CCOC(=O)CC(C)=O", "CCOC(C)=O,CC(=O)Cl", 1, 500, 0, True
    yield "registry-22I", "CCCC(=O)O", "CCOC(=O)CC(=O)OCC,CCBr", 4, 500, 1, True
    yield "registry-22II", "O=C(O)C1CCCC1", "CCOC(=O)CC(=O)OCC,BrCCCCCl", 5, 500, 1, True
    yield "keto-ester-homolog", "CCC(=O)CCCCO", "CCC(=O)CCCC(=O)OCC", 3, 500, 1, True
    yield "amide-homolog", "CCC(=O)NCCC", "CCOC(=O)CC,CCCBr", 2, 500, 2, True
    yield "beta-keto-ester-homolog", "CCOC(=O)CC(=O)CC", "CCOC(C)=O,CCC(=O)Cl", 1, 500, 0, True


def carbon_indices(smiles):
    return {a.GetIdx() for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomicNum() == 6}


def audit(route, steps, stock, target, budget, carbon_stock=False):
    """Return observed graph features, or None for a failed exact replay."""
    if not 1 <= len(steps) == route.steps <= budget or steps[-1].product != target:
        return None
    needed = {target}
    for step in reversed(steps):
        if step.product not in needed:
            return None
        needed.remove(step.product)
        needed.update(step.inputs)
    if not needed <= stock or needed != set(route.starting_materials):
        return None
    if carbon_stock:
        sources = {s: carbon_indices(s) for s in needed}
        origins = steps[-1].route_origins
        if set(origins) != carbon_indices(target):
            return None
        for ref in origins.values():
            if not ref or ref[0] != "starting material" or ref[2] not in sources.get(ref[1], ()):
                return None

    made, uses, features = set(), Counter(), set()
    for index, step in enumerate(steps, 1):
        inputs = set(step.inputs)
        if step.step != index or not inputs <= stock | made or step.product in stock | made:
            return None
        replay = kit.reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
        if any(replay[k] for k in ("blocked", "invalid_outcomes", "hit_match_cap")):
            return None
        if step.product != step.forward_product or not any(step.product in g for g in replay["outcomes"]):
            return None
        if len(inputs & made) >= 2:
            features.add("convergent")
        uses.update(inputs & made)
        if kit.reaction_registry[step.reaction]["category"] == "protection":
            features.add("protection")
        made.add(step.product)
    if any(n > 1 for n in uses.values()):
        features.add("shared")
    return features


def evaluate(case, target, stock, max_steps, max_nodes, forward_depth=None, carbon_stock=False):
    inventory = stock.split(",")
    options = {} if forward_depth is None else dict(forward_depth=forward_depth, carbon_stock=carbon_stock)
    result = kit.plan_retrosynthesis(
        target, inventory, max_steps=max_steps, max_nodes=max_nodes, stock_only=True,
        strict_stereo=True, allow_target_variants=False, ai_assist=False, show=False, **options,
    )
    verified = []
    for route in result["routes"].itertuples():
        table = result["steps"]
        steps = list(table[table.route == route.route].itertuples())
        features = audit(route, steps, set(map(Chem.CanonSmiles, inventory)), Chem.CanonSmiles(target),
                         max_steps, carbon_stock)
        if features is not None:
            verified.append((len(steps), features))
    if case == "convergent" and not any("convergent" in f and "shared" not in f for _, f in verified):
        raise ValueError("No independently prepared branches in the convergent probe")
    return dict(
        case=case, target=target, stock=stock, max_steps=max_steps, max_nodes=max_nodes, **options,
        status=result["status"], limited=int(result["limited"]), expanded=result["expanded"],
        found=result["found"], displayed=len(result["routes"]), exact_replays=len(verified),
        shortest=min((n for n, _ in verified), default=""),
        features=";".join(sorted(set().union(*(f for _, f in verified)))),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--challenge", action="store_true", help="use the separate challenge panel and CSVs")
    parser.add_argument("--verify", action="store_true", help="compare live results with frozen baseline")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--current", action="store_true", help="write current.csv")
    output.add_argument("--baseline", action="store_true", help="create baseline.csv once")
    args = parser.parse_args()
    base = HERE / "challenge-baseline.csv" if args.challenge else BASE
    current = HERE / ("challenge-current.csv" if args.challenge else "current.csv")
    if args.baseline and (args.verify or base.exists()):
        parser.error("baseline creation requires an absent baseline and no --verify")
    inputs = list(challenges() if args.challenge else cases())
    fields = INPUTS + (("forward_depth", "carbon_stock") if args.challenge else ())
    if args.verify:
        with base.open(encoding="utf-8", newline="") as stream:
            baseline = list(csv.DictReader(stream))
        if [tuple(r[k] for k in fields) for r in baseline] != [tuple(map(str, c)) for c in inputs]:
            raise SystemExit("Panel or budget differs from frozen baseline")
        # A before/after comparison alone cannot detect loss of a newly solved case.
        if current.exists():
            with current.open(encoding="utf-8", newline="") as stream:
                retained = list(csv.DictReader(stream))
            if [tuple(r[k] for k in fields) for r in retained] != [tuple(map(str, c)) for c in inputs]:
                raise SystemExit("Current snapshot inputs or budgets changed")
        else:
            retained = baseline
    print("Engine:", kit.__file__, flush=True)
    rows = []
    failures = []
    for i, case in enumerate(inputs):
        row = evaluate(*case)
        rows.append(row)
        name = row["case"]
        print(name, row["status"], "limited:", row["limited"], "expanded:", row["expanded"],
              f'replayed: {row["exact_replays"]}/{row["displayed"]}', row["features"], flush=True)
        if (bool(row["found"]) != bool(row["displayed"]) or row["displayed"] != row["exact_replays"]
                or bool(row["found"]) != (row["status"] == "stock matched")
                or row["expanded"] > row["max_nodes"]):
            failures.append(f"{name}: inconsistent search, budget or replay")
        if args.verify:
            old = baseline[i]
            for key, value in row.items():
                if str(value) != old[key]:
                    print(f"  {key}: {old[key]} -> {value}")
            if int(old["exact_replays"]) and not row["exact_replays"]:
                failures.append(f"{name}: lost exact hit")
            if int(retained[i]["exact_replays"]) and not row["exact_replays"]:
                failures.append(f"{name}: lost current exact hit")
            if "protection" in retained[i]["features"].split(";") and "protection" not in row["features"].split(";"):
                failures.append(f"{name}: lost current protection route")
            feature = name.split("-")[0]
            if feature in old["features"].split(";") and feature not in row["features"].split(";"):
                failures.append(f"{name}: lost {feature} probe")
    print(f'{sum(bool(r["exact_replays"]) for r in rows)}/{len(rows)} exact targets;',
          sum(r["exact_replays"] for r in rows), "routes;", sum(r["limited"] for r in rows), "limited")
    if (args.current or args.baseline) and not failures:
        path = base if args.baseline else current
        with path.open("x" if args.baseline else "w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
