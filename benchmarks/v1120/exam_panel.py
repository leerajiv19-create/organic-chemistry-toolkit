"""Offline CU3451 structure probes. Print CSV by default; --save creates a snapshot."""

import argparse
import csv
import sys
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE.parent))
import organic_chemistry_toolkit as kit
from phase5.run import audit

STOCK = ["C1=CCCC1", "C=CCCC"]
TARGET = "CCCCCOC1CCCC1"
# Partner-bearing rows use explicit binary templates rather than reagent prediction.
CASES = [
    ("ex2.3a", "C=C(C)CCC", "BH3", "CCC[C@H](C)CO CCC[C@@H](C)CO"),
    ("ex2.3b", "BrCCC1CCCCC1", "NaI/acetone", "ICCC1CCCCC1"),
    ("ex2.3c", "CC1=CCCC1", "mCPBA", "C[C@]12CCC[C@H]1O2 C[C@@]12CCC[C@@H]1O2"),
    ("ex2.3d.ring", STOCK[0], "H2O/H+", "OC1CCCC1"),
    ("ex2.3d.chain1", STOCK[1], "BH3", "CCCCCO"),
    ("ex2.3d.chain2", "CCCCCO", "PBr3", "CCCCCBr"),
    ("ex2.3d.join", "OC1CCCC1", "Williamson ether synthesis", TARGET, "CCCCCBr"),
    ("ex3.2a", "C#CC1CCC1", "acetylide alkylation", "CC#CC1CCC1", "CI"),
    ("ex3.2b", "c1ccc2c(c1)CCCC2", "Na/NH3", "C1=CCC2=C(C1)CCCC2"),
    ("ex3.3b.1", "C#C", "acetylide alkylation", "C#CCC", "CCBr"),
    ("ex3.3b.2", "C#CCC", "acetylide alkylation", "CCC#CCCC", "CCCBr"),
    ("ex3.3b.3", "CCC#CCCC", "Na/NH3", "CC/C=C/CCC"),
    ("ex3.3c", "c1ccccc1", "HNO3/H2SO4", "O=[N+]([O-])c1ccccc1"),
]


def products(groups):
    return {Chem.CanonSmiles(s) for group in groups for s in group}


def connectivity(smiles):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in smiles}


def forward(case, substrate, reagent, expected, partner=None):
    wanted = products([expected.split()])
    favored = set()
    if partner:
        result = kit.reaction_outcomes(substrate, reagent, partner)
        actual = products(result["outcomes"])
        status = "template"
        if any(result[k] for k in ("blocked", "invalid_outcomes", "hit_match_cap")):
            status = "incomplete"
    else:
        result = kit.predict_reaction(substrate, reagent, enumerate_faces=True,
                                      solvent="methanol" if case == "ex3.2b" else "")
        actual = products(result["candidates"]["products"])
        favored = products(result["favored_groups"])
        status = result["status"]
    return dict(case=case, inputs=" ".join(filter(None, (substrate, partner))), operation=reagent,
                expected=" ".join(sorted(wanted)), status=status, candidates=" ".join(sorted(actual)),
                connectivity_included=connectivity(wanted) <= connectivity(actual),
                exact_included=wanted <= actual, exact_set=wanted == actual,
                favored=" ".join(sorted(favored)), favored_exact=(wanted == favored if favored else ""),
                route_audit="")


def autonomous():
    result = kit.plan_retrosynthesis(
        TARGET, STOCK, max_steps=5, max_nodes=500, forward_depth=2, carbon_stock=True,
        strict_stereo=True, stock_only=True, allow_target_variants=False, ai_assist=False, show=False,
    )
    routes = []
    verified = 0
    for route in result["routes"].itertuples():
        table = result["steps"]
        steps = list(table[table.route == route.route].itertuples())
        passed = audit(route, steps, set(map(Chem.CanonSmiles, STOCK)), Chem.CanonSmiles(TARGET), 5, True)
        verified += passed is not None
        routes.append("; ".join(f"{s.reaction}: {' + '.join(s.inputs)} -> {s.product}" for s in steps))
    return dict(case="ex2.3d.search", inputs=" ".join(STOCK), operation="plan_retrosynthesis",
                expected=TARGET, status=result["status"], candidates=" | ".join(routes),
                route_audit=f"{verified}/{len(routes)} verified; expanded={result['expanded']}; "
                            f"limited={result['limited']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    rows = [forward(*case) for case in CASES]
    rows.append(autonomous())
    output = HERE / "exam_results.csv"
    stream = output.open("x", encoding="utf-8", newline="") if args.save else sys.stdout
    try:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    finally:
        if args.save:
            stream.close()
