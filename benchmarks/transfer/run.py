"""Original course-style transfer problems, independent of the Chemistry Steps scores."""

from pathlib import Path

import pandas as pd
from rdkit import Chem

import organic_chemistry_toolkit as octk


# Input, reagent, partner, expected product, optional separate ranking check.
# None in the product column requires withholding all products in this model.
QUESTIONS = [
    ("CC#CCC=O", "Grignard", "CC[Mg]Br", "CC#CCC(O)CC", False),
    ("C#CCC=O", "Grignard", "CC[Mg]Br", None, False),
    ("C#CCCC=O", "RLi", "CC[Li]", None, False),
    ("CC=O", "Grignard", "C#C[Mg]Br", "C#CC(C)O", False),
    ("O=CCC(=O)N", "Grignard", "C[Mg]Br", None, False),
    ("O=Cc1cc[nH]c1", "RLi", "C[Li]", None, False),
    ("CCC=O", "Grignard", "O=CCC[Mg]Br", None, False),
    ("CCC=O", "RLi", "CC(=O)CC[Li]", None, False),
    ("CC(C)C=O", "Grignard", "OCC[Mg]Cl", None, False),
    ("CC(C)C=O", "Grignard", "COCC[Mg]Cl", "COCCC(O)C(C)C", False),
    ("CC(=O)CC(=O)OC", "LiAlH4", None, None, False),
    ("CC(=O)CC(=O)OC", "NaBH4", None, "CC(O)CC(=O)OC", False),
    ("O=CCCC#N", "LiAlH4", None, None, False),
    ("O=CCCC#N", "NaBH4", None, "OCCCC#N", False),
    ("CC(C)(C)CBr", "NaCN", None, None, False),
    ("CCCCCBr", "NaCN", None, "CCCCCC#N", True),
    ("CC(C)CC=C", "HBr/ROOR", None, "CC(C)CCCBr", False),
    ("CC(C)(C)CC(C)(C)C", "Br2/hv", None, "CC(C)(C)C(Br)C(C)(C)C", True),
    ("CC(C)(C)CC(C)(C)C", "Cl2/hv", None, "ClCC(C)(C)CC(C)(C)C", True),
    ("CC(=O)CC(C)CC=O", "NaBH4", None, "CC(=O)CC(C)CCO", True),
]


def checks():
    for s, reagent, partner, product, ranked in QUESTIONS:
        result = octk.predict_reaction(s, reagent, second=partner)
        label = f"{s} + {partner} · {reagent}" if partner else f"{s} · {reagent}"
        groups = list(result["candidates"].products)
        complete = result["status"] != "incomplete"
        if product is None:
            yield "abstention", label, "no supported candidate", groups, complete and not groups
        else:
            expected = Chem.CanonSmiles(product)
            yield "candidate", label, expected, groups, complete and any(expected in g for g in groups)
            if ranked:
                yield "sole favored", label, expected, result["favored"], result["favored"] == (expected,)

    tied = octk.predict_reaction("CCC(C)C(C)C", "Br2/hv")
    wanted = {Chem.CanonSmiles(s) for s in ("CCC(Br)(C)C(C)C", "CCC(C)C(Br)(C)C")}
    leaders = {s for group in tied["favored_groups"] for s in group}
    yield "shared preference", "two tertiary sites · Br2/hv", sorted(wanted), sorted(leaders), (
        leaders == wanted and tied["favored"] is None
    )

    for s, reagent, kind, product in [
        ("CCC[C@H](Br)C", "NaN3", "SN2", "CCC[C@@H](N=[N+]=[N-])C"),
        ("CCC[C@@H](Br)C", "NaSH", "SN2", "CCC[C@H](S)C"),
        ("CCCCC=C", "HBr", "polar addition", "CCCCC(Br)C"),
    ]:
        report = octk.generate_mechanism(s, reagent, show=False)
        label = f"{s} · {reagent}"
        paths = report["steps"]
        verified = any(
            set(path.mechanism) == {kind} and path.verified.all()
            and path.electrons.nunique() == path.charge.nunique() == 1
            and path.after.tolist()[:-1] == path.before.tolist()[1:]
            and Chem.CanonSmiles(product) in {Chem.CanonSmiles(s) for s in path.iloc[-1].after.split(".")}
            for _, path in paths.groupby("path")
        )
        yield "mechanism", label, kind, paths.mechanism.tolist(), verified

    for alkene, allowed, forbidden in [
        ("CC/C=C/CC", "CC[C@H]1CC=CC[C@@H]1CC", "CC[C@H]1CC=CC[C@H]1CC"),
        ("CC/C=C\\CC", "CC[C@H]1CC=CC[C@H]1CC", "CC[C@H]1CC=CC[C@@H]1CC"),
    ]:
        result = octk.reaction_outcomes("C=CC=C", "Diels-Alder", alkene)
        groups = result["outcomes"]
        ok = (Chem.CanonSmiles(allowed),) in groups and (Chem.CanonSmiles(forbidden),) not in groups
        yield "relative stereo", alkene, allowed, groups, ok and not result["invalid_outcomes"]

    for start, target, arrows, options, intermediate in [
        ("CCCCBr", "CCCCC(=O)O", ["?", "nitrile hydrolysis"], ["NaOH", "NaCN"], "CCCCC#N"),
        ("CCC(C)CO", "CCC(C)C#N", ["PCC", "?"], ["aldehyde to nitrile", "Jones"], "CCC(C)C=O"),
        ("CCCCC=O", "CCCCCO", ["?"], ["LiAlH4", "NaBH4"], None),
    ]:
        structures = [start, "?", target] if intermediate else [start, target]
        answer = octk.solve_synthesis_puzzle(structures, arrows, choices=options)
        if intermediate:
            observed = [s[1] for s in answer["answers"].structures]
            expected = [Chem.CanonSmiles(intermediate)]
        else:
            observed = sorted(answer["steps"].reagent)
            expected = sorted(options)
        yield "puzzle", f"{start} → {target}", expected, observed, not answer["limited"] and observed == expected

    for stock, target, steps, want in [
        (["CCCCCBr", "CCC=O"], "CCCCCC(O)CC", 2, True),
        (["CCCCCBr", "CCC=O"], "CCCCCC(O)CC", 1, False),
        (["CCCCBr"], "CCCCC#N", 1, False),
        (["CCC(=O)OCCCC"], "CCCC=O", 2, True),
        (["CCC(C)=O"], "CC[C@@H](C)O", 1, False),
        (["C=CCCCC"], "C/C=C/CCC", 1, True),
        (["C=CCCCC"], r"C/C=C\CCC", 1, True),
        (["C=CCCCC"], "CC/C=C/CC", 1, False),
        (["CC(Br)CCCC"], "C/C=C/CCC", 1, False),
    ]:
        result = octk.plan_retrosynthesis(target, stock, max_steps=steps, carbon_stock=True, show=False)
        found = result["status"] == "stock matched"
        ok = found if want else not result["found"] and not result["limited"]
        yield "stock search", f"{stock} → {target} in {steps}", want, result["status"], ok


if __name__ == "__main__":
    rows = pd.DataFrame(checks(), columns=["measure", "question", "expected", "observed", "passed"])
    rows.to_csv(Path(__file__).with_name("results.csv"), index=False)
    print(rows.groupby("measure").passed.agg(["sum", "size"]))
    if not rows.passed.all():
        print(rows[~rows.passed].to_string(index=False))
        raise SystemExit(1)
