"""Supplemental checks. Never count these in the original 47-case comparison."""

import csv
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit


def run():
    # PDF page, substrate, reagent, expected product, characteristic step, check sole preference?
    for page, substrate, reagent, target, action, preference in [
        ("5", "C[C@H]1CC[C@@H](I)CC1", "NaSMe", "C[C@H]1CC[C@H](SC)CC1", "Backside", False),
        ("7", "CC(C)C(Br)CC", "H2O", "CC(C)(O)CCC", "hydride shift", True),
        ("13", "C=C1C=CCCC1", "HCl (thermodynamic)", "CC1=CC(Cl)CCC1", "Remote halide", True),
        ("14", "CC[C@@H](Br)C", "NaN3", "CC[C@H](N=[N+]=[N-])C", "Backside", False),
        ("16", "CC1C=CC=CC1C", "HBr", "CC1CC=CC(Br)C1C", "Remote halide", False),
        ("22", "C[C@H](Cl)Cc1cccc(C(=O)CCl)c1", "NaSPh", "C[C@H](Cl)Cc1cccc(C(=O)CSc2ccccc2)c1", "Backside", True),
        ("23.1", "CC1(C)C=CCCC1", "H2O/H+", "CC1(O)C(C)CCCC1", "methyl shift", False),
        ("23.2", "CC(Br)C(C)C", "EtOH", "CC(OCC)C(C)C", "Solvent captures", False),
        ("23.2", "CC(Br)C(C)C", "EtOH", "CCC(C)(C)OCC", "hydride shift", False),
        ("27a", "CCC(c1ccccc1)C(Cl)C", "MeOH", "CCC(OC)(CC)c1ccccc1", "hydride shift", True),
        ("27b", "CC(C)CC(C)=C", "H2O/H+", "CC(C)CC(C)(C)O", "Water attacks", True),
        ("28", "OCCCC=C", "Br2", "BrC[C@H]1CCCO1", "bromonium", False),
        ("28", "OCCCC=C", "Br2", "BrC[C@@H]1CCCO1", "bromonium", False),
        ("29", "CC(C)=CCCCC1OC1(C)C", "H2O/H+", "CC(C)=C1CCCC(O)C1(C)C", "epoxide opens", False),
    ]:
        result = kit.generate_mechanism(substrate, reagent, show=False)
        goal = Chem.CanonSmiles(target)
        verified = []
        steps = result["steps"]
        if not steps.empty:
            for _, path in steps.groupby("path"):
                if goal not in Chem.MolToSmiles(Chem.MolFromSmiles(path.after.iloc[-1])).split("."):
                    continue
                if (path.verified.all() and any(action in title for title in path.action)
                        and path.after.tolist()[:-1] == path.before.tolist()[1:]
                        and all(kit.check_balance([r.before], [r.after])["balanced"] for r in path.itertuples())):
                    verified = path.action.tolist()
                    break
        favored = kit.predict_reaction(substrate, reagent)["favored"]
        yield [page, reagent, goal, "match" if verified else "review", " → ".join(verified),
               result["status"], ("match" if favored == (goal,) else "review") if preference else ""]


if __name__ == "__main__":
    rows = list(run())
    with Path(__file__).with_name("review.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["page", "reagent", "target", "target path", "steps", "overall status", "sole favored"])
        writer.writerows(rows)
    for index in (3, 6):
        print(sum(r[index] == "match" for r in rows), "/", sum(bool(r[index]) for r in rows))
