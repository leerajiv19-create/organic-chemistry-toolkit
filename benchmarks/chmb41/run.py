"""CHMB41: manual PDF transcriptions; offline checks with separate before/after snapshots."""

import argparse
import csv
from itertools import pairwise
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit


def run():
    rows = []
    profiles = set(kit.reagent_reference().reagent)

    def check(page, metric, expected, actual):
        rows.append([page, metric, expected, actual, "match" if expected == actual else "review"])

    def products(page, substrate, reagent, goal, *, mode="connectivity", solvent=""):
        exact = mode == "exact"
        wanted = Chem.CanonSmiles(goal, useChiral=exact)
        if reagent not in profiles:
            result = "profile unavailable"
        else:
            report = kit.predict_reaction(substrate, reagent, solvent=solvent)
            groups = report["candidates"].products if mode != "favored" else report["favored_groups"]
            observed = sorted({Chem.CanonSmiles(s, useChiral=exact) for group in groups for s in group})
            result = wanted if wanted in observed and (mode != "favored" or len(observed) == 1) else observed
        check(page, f"{reagent} {mode}", wanted, result)

    def guided(page, initial, steps, target):
        pool = {initial}
        for name, partner in steps:
            pool = {s for start in pool for group in kit.reaction_outcomes(start, name, partner)["outcomes"]
                    for s in group}
        check(page, "guided exact product", Chem.CanonSmiles(target), next(iter(pool)) if len(pool) == 1 else sorted(pool))

    check("Ch1 p35", "valence electrons", 24, kit.verify_smiles("CC(=O)O")["valence_electrons"])
    for page, structures in [
        ("Ch2 p29 distance", ["CCC(Cl)C(=O)O", "CC(Cl)CC(=O)O", "ClCCCC(=O)O", "CCCC(=O)O"]),
        ("Ch2 p29 count", ["ClC(Cl)(Cl)C(=O)O", "ClC(Cl)C(=O)O", "ClCC(=O)O", "CC(=O)O"]),
        ("Ch2 p44", ["C#C", "C=C", "CC"]),
    ]:
        sites = kit.compare_acidity(structures).groupby("compound").midpoint.min()
        numbers = [sites.get(s) for s in structures]
        check(page, "strict acidity order", True, None not in numbers and all(a < b for a, b in pairwise(numbers)))
    for carbons, count in [(5, 3), (6, 5), (7, 9)]:
        formula = f"C{carbons}H{2 * carbons + 2}"
        check("Ch3 p12", formula + " distinct graphs", count, kit.solve_spectra(formula, ir=[2950])["searched"])
    for tag, expected in [("@@", ["axial", "equatorial"]), ("@", ["equatorial", "equatorial"])]:
        chairs = kit.chair_analysis(f"C[C@H]1CC[C{tag}H](C)CC1", n=30)
        check("Ch3 p110", "lowest sampled chair " + tag, expected,
              sorted(chairs.query("id == @chairs.id.iloc[0] and element == 'C'").position))
    check("Ch4 p45", "configuration", "S", kit.assign_rs("C[C@H](O)C=C")[1]["configuration"])
    check("Ch4 p61", "meso tartaric acid", True, kit.meso_check("O=C(O)[C@H](O)[C@H](O)C(=O)O"))
    check("Ch5 p31", "alkene geometry", "E", kit.assign_ez("ClC/C(Cl)=C(/CC)C=C").configuration.iloc[0])
    products("Ch5 p48 / Ch6 p4", "CC=C", "HBr", "CC(Br)C", mode="favored")
    products("Ch7 p30", "CCC#C", "H2/Pd-C", "CCCC")
    products("Ch7 p30", "CCC#CC", "Lindlar", "CC/C=C\\C", mode="exact")
    guided("Ch7 p39", "C#C", [("acetylide alkylation", "CCCl"), ("acetylide alkylation", "CBr")], "CCC#CC")
    guided("Ch8 p39", "C=CC=C", [("Diels-Alder", "O=C1OC(=O)C=C1")], "O=C1OC(=O)[C@@H]2CC=CC[C@H]12")
    for page, start, expected in [("Ch9 p125", "CC(Cl)C", ["E2", "SN2"]), ("Ch9 p126", "CC(C)(C)Br", ["E2"])]:
        r = kit.predict_reaction(start, "NaOEt", solvent="ethanol")
        check(page, "mechanism set", expected, sorted(set(r["candidates"].mechanism)))
    products("Ch9 p126", "CC(C)(C)Br", "EtOH", "CCOC(C)(C)C")
    for s, goal in [("CCO", "CC=O"), ("CC(C)O", "CC(C)=O")]:
        products("Ch10 p40", s, "NaOCl/AcOH", goal)
    for name, goal in [("epoxide methyl opening", "CCC(C)O"), ("epoxide methanol opening", "COC(C)CO")]:
        check("Ch10 p54", name + " regioselectivity", [(goal,)], kit.reaction_outcomes("CC1CO1", name)["major_outcomes"])

    products("Review p1", "BrCC1=CCCCC1", "MeOH", "COCC1=CCCCC1")
    products("Review p5", "C[C@H]1CC[C@@H](I)CC1", "NaSMe", "C[C@H]1CC[C@H](SC)CC1", mode="exact", solvent="acetone")
    products("Review p7", "CC(C)C(Br)CC", "H2O", "CC(C)(O)CCC")
    guided("Review p8 / Ch7 p42", "C#C", [("acetylide alkylation", "C=CCBr"),
           ("terminal alkene hydroboration", None), ("terminal alkyne hydroboration", None)], "OCCCCC=O")
    products("Review p12", "CCC#C", "HgSO4/H2SO4/H2O", "CCC(C)=O")
    products("Review p12 bulky borane proxy", "CCC#C", "9-BBN/H2O2", "CCCC=O")
    products("Review p13", "C=C1C=CCCC1", "HCl", "CC1=CC(Cl)CCC1")
    products("Review p14", "CC[C@@H](Br)C", "NaN3", "CC[C@H](N=[N+]=[N-])C", mode="exact", solvent="DMF")
    for label, goal in [("1,2", "CC1CC(Br)C=CC1C"), ("1,4", "CC1CC=CC(Br)C1C")]:
        products("Review p16 " + label, "CC1C=CC=CC1C", "HBr", goal)
    for page, start, partner, goal in [
        ("Review p18a", "C#Cc1ccccc1", "BrCC1CCCCC1", "c1ccccc1/C=C/CC1CCCCC1"),
        ("Review p18b", "C=Cc1ccccc1", "CCBr", "CCOCCc1ccccc1"),
    ]:
        plan = kit.plan_retrosynthesis(goal, [start, partner], stock_only=True, max_steps=3, max_nodes=100, show=False)
        available = {Chem.CanonSmiles(s) for s in (start, partner)}
        if plan["found"]:
            for step in plan["steps"].query("route == 1").itertuples():
                replay = kit.reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
                if not set(step.inputs) <= available or not any(step.product in g for g in replay["outcomes"]):
                    break
                available.add(step.product)
        check(page, "exact stock route with supplied partner", True, Chem.CanonSmiles(goal) in available)
    products("Review p22", "C[C@H](Cl)Cc1cccc(C(=O)CCl)c1", "NaSPh",
             "C[C@H](Cl)Cc1cccc(C(=O)CSc2ccccc2)c1", mode="favored", solvent="acetone")
    products("Review p23.1", "CC1(C)C=CCCC1", "H2O/H+", "CC1(O)C(C)CCCC1")
    for goal in ["CC(OCC)C(C)C", "CCC(C)(C)OCC"]:
        products("Review p23.2", "CC(Br)C(C)C", "EtOH", goal)
    for label, reagent, goal in [("B", "Hg(OAc)2/MeOH/NaBH4", "CC(C)C(OC)c1ccccc1"),
                                 ("C", "mCPBA", "CC1(C)OC1c1ccccc1"), ("D", "H2/Pd-C", "CC(C)Cc1ccccc1")]:
        products("Review p26" + label, "CC(C)=Cc1ccccc1", reagent, goal)
    products("Review p27a", "CCC(c1ccccc1)C(Cl)C", "MeOH", "CCC(OC)(CC)c1ccccc1")
    products("Review p27b", "CC(C)CC(C)=C", "H2O/H+", "CC(C)CC(C)(C)O", mode="favored")
    products("Review p28 #26", "OCCCC=C", "Br2", "BrCC1CCCO1")
    products("Review p29 #27", "CC(C)=CCCCC1OC1(C)C", "H2O/H+", "CC(C)=C1CCCC(O)C1(C)C")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    rows = run()
    path = Path(__file__).with_name("baseline.csv" if args.baseline else "results.csv")
    with path.open("x" if args.baseline else "w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["source", "measure", "expected", "observed", "status"])
        writer.writerows(rows)
    print(sum(row[-1] == "match" for row in rows), "/", len(rows))
    for row in rows:
        if row[-1] == "review":
            print(*row)
