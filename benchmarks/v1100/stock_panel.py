"""Autonomous coupling searches and independent exact-stock replay. CSV to stdout."""

import argparse
import csv
import sys
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit


PH_B = "OB(O)c1ccccc1"
PH_PIN = "CC1(C)OB(c2ccccc2)OC1(C)C"
BI = "c1ccccc1-c1ccccc1"
ME_BI = "Cc1ccc(-c2ccccc2)cc1"
CHIRAL = "C[C@H](O)c1ccc(-c2ccccc2)cc1"
ACRYLATE = "C=CC(=O)OC"

# Original endpoints; no steps, intermediates or reaction hints sent to the planner.
# ID, expected inclusion, total step budget, target, structural stock
CASES = (
    ("acid-Br", True, 1, BI, ("Brc1ccccc1", PH_B)),
    ("acid-I", True, 1, ME_BI, ("Cc1ccc(I)cc1", PH_B)),
    ("acid-swapped", True, 1, ME_BI, ("Ic1ccccc1", "Cc1ccc(B(O)O)cc1")),
    ("acid-meta-para", True, 1, "COc1cccc(-c2ccc(F)cc2)c1",
     ("COc1cccc(Br)c1", "Fc1ccc(B(O)O)cc1")),
    ("pin-Br", True, 1, BI, ("Brc1ccccc1", PH_PIN)),
    ("pin-I", True, 1, ME_BI, ("Cc1ccc(I)cc1", PH_PIN)),
    ("pin-swapped", True, 1, ME_BI, ("Ic1ccccc1", "Cc1ccc(B2OC(C)(C)C(C)(C)O2)cc1")),
    ("make-pin-Br-Br", True, 2, ME_BI, ("Cc1ccc(Br)cc1", "Brc1ccccc1")),
    ("make-pin-Br-I", True, 2, "COc1ccc(-c2cccc(F)c2)cc1",
     ("COc1ccc(Br)cc1", "Fc1cccc(I)c1")),
    ("two-sites", True, 1, "Brc1ccc(-c2ccccc2)cc1", ("Brc1ccc(I)cc1", PH_B)),
    ("remote-stereo", True, 1, CHIRAL, ("C[C@H](O)c1ccc(I)cc1", PH_B)),
    ("terminal-alkyne", True, 1, "Cc1ccc(C#Cc2ccccc2)cc1",
     ("Cc1ccc(I)cc1", "C#Cc1ccccc1")),
    ("alkyl-alkyne", True, 1, "CCC#Cc1ccc(F)cc1", ("Fc1ccc(Br)cc1", "C#CCC")),
    ("heck-E", True, 1, "COC(=O)/C=C/c1ccccc1", ("Ic1ccccc1", ACRYLATE)),
    ("wrong-position", False, 1, ME_BI, ("Cc1cccc(I)c1", PH_B)),
    ("wrong-hand", False, 1, CHIRAL, ("C[C@@H](O)c1ccc(I)cc1", PH_B)),
    ("heck-Z", False, 1, "COC(=O)/C=C\\c1ccccc1", ("Ic1ccccc1", ACRYLATE)),
    ("missing-partner", False, 1, ME_BI, ("Cc1ccc(I)cc1",)),
)


def carbons(smiles):
    return {a.GetIdx() for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomicNum() == 6}


def audit(route, steps, stock, target, budget):
    """Replay every step even if an earlier check fails."""
    available = stock.copy()
    valid = 0 < len(steps) == route.steps <= budget
    for i, step in enumerate(steps, 1):
        replay = kit.reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
        valid &= (
            step.step == i and set(step.inputs) <= available and step.product not in available
            and step.product == step.forward_product
            and not any(replay[k] for k in ("blocked", "invalid_outcomes", "hit_match_cap"))
            and any(step.product in group for group in replay["outcomes"])
        )
        available.add(step.product)

    needed = {target}
    for step in reversed(steps):
        valid &= step.product in needed
        needed.discard(step.product)
        needed.update(step.inputs)
    if not valid or needed != set(route.starting_materials) or not needed <= stock:
        return False
    sources = {s: carbons(s) for s in needed}
    origins = steps[-1].route_origins
    return set(origins) == carbons(target) and all(
        ref and ref[0] == "starting material" and ref[2] in sources.get(ref[1], ())
        for ref in origins.values()
    )


def evaluate(case, expected, budget, target, inventory, depth):
    options = dict(max_steps=budget, max_nodes=100, top=30, forward_depth=depth,
                   stock_only=True, carbon_stock=True, strict_stereo=True,
                   allow_target_variants=False, ai_assist=False, show=False)
    result = kit.plan_retrosynthesis(target, list(inventory), **options)
    stock = set(map(Chem.CanonSmiles, inventory))
    exact = Chem.CanonSmiles(target)
    pin = Chem.MolFromSmarts("cB1OC(C)(C)C(C)(C)O1")
    routes, table = result["routes"], result["steps"]
    verified = made_pin = competing = 0
    paths = []
    for route in routes.itertuples():
        steps = list(table[table.route == route.route].itertuples())
        competing += sum(step.alternatives > 0 for step in steps)
        if audit(route, steps, stock, exact, budget):
            verified += 1
            made_pin += any(Chem.MolFromSmiles(s.product).HasSubstructMatch(pin) for s in steps[:-1])
            paths.append(" > ".join(s.reaction for s in steps))
    return dict(case=case, expected=int(expected), target=target, stock=";".join(inventory),
                **options, status=result["status"], limited=int(result["limited"]),
                expanded=result["expanded"], found=result["found"], displayed=len(routes),
                exact_hit=int(verified > 0), exact_replays=verified, failed_replays=len(routes)-verified,
                competing_steps=competing, generated_pin_routes=made_pin,
                verified_paths=" | ".join(paths))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Create a new CSV; existing files refused")
    args = parser.parse_args()
    stream = args.output.open("x", encoding="utf-8", newline="") if args.output else sys.stdout
    try:
        writer = None
        for case in CASES:
            for depth in (0, 1):
                row = evaluate(*case, depth)
                if writer is None:
                    writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
    finally:
        if args.output:
            stream.close()


if __name__ == "__main__":
    main()
