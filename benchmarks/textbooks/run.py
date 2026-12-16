"""Offline textbook probes. Page numbers are one-based PDF positions."""

import argparse
import csv
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as k


def canon(s):
    return Chem.CanonSmiles(s)


def route(goal, stock):
    plan = k.plan_retrosynthesis(goal, stock, stock_only=True, max_steps=3, max_nodes=100, show=False)
    pool = set(map(canon, stock))
    if plan["found"]:
        for step in plan["steps"].query("route == 1").itertuples():
            if not set(step.inputs) <= pool:
                return False
            replay = k.reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
            if not any(step.product in group for group in replay["outcomes"]):
                return False
            pool.add(step.product)
    return canon(goal) in pool


def guided(start, steps):
    pool = {start}
    for op, partner in steps:
        pool = {p for s in pool for g in k.reaction_outcomes(s, op, partner)["outcomes"] for p in g}
    return sorted(pool)


def count_stereo(s):
    with redirect_stdout(StringIO()) as text:
        k.stereoisomers(s)
    return int(text.getvalue().splitlines()[0].split(":")[-1])


def run():
    rows = []

    def check(ref, metric, inputs, expected, calculate, *, inclusion=False, tol=None):
        try:
            actual = calculate()
            ok = expected in actual if inclusion else actual == expected
            if tol is not None:
                ok = abs(expected - actual) <= tol + 1e-9
            status = "match" if ok else "review"
        except ValueError as error:
            actual, status = str(error), "unsupported"
        rows.append([ref, metric, inputs, expected, actual, status])

    def reaction(ref, s, reagent, goal, favored=False, arrows=False, connectivity=False):
        def key(p):
            return Chem.CanonSmiles(p, useChiral=not connectivity)
        check(ref, "candidate connectivity" if connectivity else "candidate", (s, reagent), key(goal),
              lambda: sorted({key(p) for g in k.predict_reaction(s, reagent)["candidates"].products for p in g}),
              inclusion=True)
        if favored:
            check(ref, "unique favored", (s, reagent), [canon(goal)],
                  lambda: sorted({p for g in k.predict_reaction(s, reagent)["favored_groups"] for p in g}))
        if arrows:
            def paths():
                result = k.generate_mechanism(s, reagent, show=False)
                return [canon(p) for _, g in result["steps"].groupby("path") if g.verified.all()
                        for p in g.after.iloc[-1].split(".")]
            check(ref, "verified path endpoint", (s, reagent), canon(goal), paths, inclusion=True)

    def template(ref, s, op, goal, partner=None):
        check(ref, "guided inclusion", (s, op, partner), canon(goal),
              lambda: guided(s, [(op, partner)]), inclusion=True)

    for atom, n in zip("BNOF", [3, 5, 6, 7]):
        check("B42 1.4 key1296", "valence", atom, n,
              lambda: k.verify_smiles(f"[{atom}]")["valence_electrons"])
    acids = [x + "CC(=O)O" for x in ("F", "Cl", "Br", "")]
    check("B99", "strict acidity", acids, True,
          lambda: k.compare_acidity(acids).groupby("compound").midpoint.min().reindex(acids).diff().iloc[1:].gt(0).all())
    check("B126 3.1a", "formula from linear example", "C17", "C17H36", lambda: k.verify_smiles("C"*17)["formula"])
    for f, n in [("C3H8O", 3), ("C4H10O", 7)]:
        check("B180 4.1", "graph count", f, n, lambda: k.solve_spectra(f, ir=[2950])["searched"])
    for f, n in [("C20H34", 4), ("C8H16", 1), ("C12H20", 3), ("C40H56", 13)]:
        check("B227 5.4 key1298", "DBE", f, n, lambda: k.degrees_of_unsaturation(f))
    reaction("B275", "C=C(C)C", "HCl", "CC(C)(C)Cl", True)
    for s, goal in [("CC#C", "C=C(C)Br"), ("CC#CC", "CC(Br)=CC")]:
        reaction("B334 7.12 inferred", s, "HBr", goal, connectivity=True)
    for ref, s, kind in [
        ("B399", "C1=CC=C1", "antiaromatic"), ("B399", "C1=CC=CC=CC=C1", "nonaromatic"),
        ("B964", "c1cc[nH]c1", "aromatic"), ("B964", "c1ccoc1", "aromatic"),
        ("B964", "c1ccsc1", "aromatic"), ("B969", "n1ccccc1", "aromatic"),
        ("S505 42.1", "CC1=CNC(=O)NC1=O", "aromatic"),
        ("S505 42.1", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", "aromatic"),
    ]:
        check(ref, "explanatory class", s, kind, lambda: k.aromaticity(s, return_details=True)["classification"])
    reaction("B428 9.3 inferred endpoint", "CBr", "NaOH", "CO", arrows=True)
    reaction("B498 10.6a inferred", "CCC(C)O", "HBr", "CCC(C)Br", True)
    check("B573", "secondary percent ±1", "butane Cl", 71,
          lambda: k.radical_sites("CCCC", "Cl").iloc[0].model_pct, tol=1)
    for s, n in [("ClC1(Cl)CCCC1", 1), ("ClC1C(Cl)CCC1", 3), ("ClC1CC(Cl)CC1", 3)]:
        check("B574 12.5", "stereoisomers per supplied skeleton", s, n, lambda: count_stereo(s))
    for f, mass in [("C5H12", 72), ("C6H12O", 100), ("C5H10O2", 102), ("C6H13NO", 115)]:
        check("B608 13.5 inferred", "supplied formula mass rounded", f, mass,
              lambda: round(k.formula_analysis(f)["exact_mass"]))
    for ref, s, n in [
        ("B660", "CC(Br)C", 2), ("B661 14.4a", "CCCC", 2),
        ("S113 13.1", "n1cncnc1", 1), ("S113 13.1", "CC1(C)CC(=O)CC(C)(C)N1", 3),
        ("S113 13.1", "COC(C)(OC)N(C)C", 3), ("S113 13.1", "CC(C)(C)OC=O", 2),
    ]:
        check(ref, "1H signal count", s, n, lambda: len(k.predict_h_nmr(s)))
    for ref, s, name in [
        ("B724", "CCOC(C)=O", "ethyl acetate"), ("B776", "CC(C)=O", "acetone"),
        ("B905", "Brc1ccccc1", "bromobenzene"), ("B905", "Clc1ccccc1", "chlorobenzene"),
        ("B905", "O=[N+]([O-])c1ccccc1", "nitrobenzene"), ("B905", "CCc1ccccc1", "ethylbenzene"),
        ("C29", "c1ccccc1", "benzene"), ("C29", "n1ccccc1", "pyridine"),
        ("C29", "Oc1ccccc1", "phenol"), ("C29", "Nc1ccccc1", "aniline"),
        ("C29", "c1ccsc1", "thiophene"), ("C71", "O=C(O)CCCCC(=O)O", "hexanedioic acid"),
    ]:
        result = k.structure_name(Chem.MolToMolBlock(Chem.MolFromSmiles(s)))
        check(ref, "Molfile name or title", s, name, lambda: [result["name"], result["title"]], inclusion=True)
    for size, stem in enumerate("meth eth prop but pent hex hept oct non dec".split(), 1):
        for page, suffix, ending in [(1293, "=C", "ene"), (1293, "#C", "yne"),
                                     (1294, "O", "ol"), (1295, "(=O)O", "oic acid")]:
            if page == 1293 and size < 2 or page == 1294 and size > 8:
                continue
            s = "C" * (size - (page == 1293)) + suffix
            if page == 1293:
                name = stem + ("-1-" if size >= 4 else "") + ending
            elif page == 1294:
                name = stem + ("an-1-" if size >= 3 else "an") + ending
            else:
                name = stem + "an" + ending
            check(f"B{page} App VI normalized", "offline systematic name", s, name,
                  lambda: k.structure_name(s)["name"])
    for s, goal in [("CCCC(O)C(CC)C=O", "CCCC=C(CC)C=O"), ("CC(=O)CC(C)(C)O", "CC(=O)C=C(C)C")]:
        template("B854 17.21 inferred", s, "aldol dehydration", goal)
    for name, pattern in zip(
        "glyceraldehyde erythrose threose ribose arabinose xylose lyxose allose altrose glucose mannose gulose idose galactose talose".split(),
        "R RR LR RRR LRR RLR LLR RRRR LRRR RLRR LLRR RRLR LRLR RLLR LLLR".split(), strict=True
    ):
        check("B989 table20.1", "Fischer OH sides", name, pattern, lambda: k.sugar_configuration(name)[2])
    check("B1028 21.3", "C2,C3 CIP", "L-threonine", ["S", "R"],
          lambda: [k.assign_rs("C[C@@H](O)[C@H](N)C(=O)O")[i]["configuration"] for i in (3, 1)])
    for ref, pks, charge, pi in [
        ("B1030", [2.34, 9.69], 1, 6.02), ("B1030", [2.18, 8.95, 10.79], 2, 9.87),
        ("B1030", [2.19, 9.67, 4.25], 1, 3.22), ("B1031 21.10a key1304", [2.02, 8.84], 1, 5.43),
        ("B1031 21.10b key1304", [2.17, 9.04, 12.48], 2, 10.76),
        ("B1031 21.10c key1304", [2.21, 9.15], 1, 5.68), ("B1031 21.10d key1304", [2.09, 9.82, 3.86], 1, 2.98),
    ]:
        check(ref, "pI ±0.005", (pks, charge), pi, lambda: k.isoelectric_point(pks, charge), tol=.005)
    for n in range(1, 4):
        s = "O=C(O)CCCCCCC" + "/C=C\\C"*n + "C"*(10-3*n)
        check("B1163", "fatty acid geometry", s, ["Z"]*n, lambda: k.assign_ez(s).configuration.tolist())
    for s, peaks in [("OCCBr", [124, 126]), ("Clc1ccc(Br)cc1", [190, 192, 194])]:
        check("S13 3.1", "major isotope cluster >10%", s, peaks,
              lambda: k.isotope_pattern(s, show=False).query("relative > 10").nominal_mass.tolist())
    check("S15-16 3.4", "automatic sole leader", "C2H3Cl3", ["CC(Cl)(Cl)Cl"],
          lambda: k.solve_spectra("C2H3Cl3", c_nmr=[45.1, 95.0])["leaders"])
    choices = ["O=C1COCC1", "OCC#CCO", "O=C1OCCC1", "C=CC(=O)OC"]
    check("S18 3.7", "DBE", "C4H6O2", 2, lambda: k.degrees_of_unsaturation("C4H6O2"))
    for part, goal, carbon, ir in zip("abcd", choices, [[214, 82, 58, 41], [62, 79], [178, 86, 40, 27],
                                                       [165, 133, 131, 54]], [[1745], [3300], [1770], [1720, 1650]]):
        for pool in (None, choices):
            check("S18-19 3.7"+part, ("shortlist" if pool else "automatic")+" sole leader",
                  (carbon, ir), [canon(goal)], lambda: k.solve_spectra("C4H6O2", c_nmr=carbon, ir=ir, candidates=pool)["leaders"])
    for s, r, goal in [("O=C1CCC1", "NaBH4", "OC1CCC1"), ("O=CC1CCCC1", "LiAlH4", "OCC1CCCC1")]:
        reaction("S43 6.1", s, r, goal, arrows=True)
    check("S43 6.1 derived puzzle", "missing reagent", "cyclobutanone to cyclobutanol", [("NaBH4",)],
          lambda: k.solve_synthesis_puzzle(["O=C1CCC1", "OC1CCC1"], ["?"], choices=["PCC", "NaBH4", "HBr"])["answers"].reagents.tolist())
    for ref, s, ph, charge in [("S63 8.1", "n1ccccc1", 1, 1), ("S63 8.1", "Cc1ccc(C(=O)O)cc1", 12, -1),
                              ("S63 8.1", "c1ccc2ccccc2c1", 1, 0), ("C191", "O=C(O)c1ccccc1", 12, -1)]:
        check(ref, "dominant charge", (s, ph), charge,
              lambda: Chem.GetFormalCharge(Chem.MolFromSmiles(k.protonation_states(s, ph).iloc[0].SMILES)))
    template("S75 9.1", "O=C1CCCCC1", "organolithium addition", "CCCCC1(O)CCCCC1", "CCCC[Li]")
    template("S75 9.1", "O=Cc1ccccc1", "organolithium addition", "C=CCC(O)c1ccccc1", "C=CC[Li]")
    template("S75 9.1", "CCC(C)=O", "Grignard addition", "CCC(C)(O)c1ccccc1", "Br[Mg]c1ccccc1")
    template("S83 10.1", "CC(=O)c1ccc(Cl)cc1", "cyanohydrin formation", "CC(O)(C#N)c1ccc(Cl)cc1")
    template("S95 11.1", "O=Cc1cccc(F)c1", "imine formation", "CN=Cc1cccc(F)c1", "CN")
    reaction("C356", "CCl", "NaSPh", "CSc1ccccc1", arrows=True)
    reaction("C410", "CC(C)(C)Br", "NaOH", "C=C(C)C", arrows=True)
    for s, product in [("C1=CCCCCC1", "Br[C@H]1CCCCC[C@@H]1Br"),
                       ("CC(C)/C=C/CC(C)C", "CC(C)[C@H](Br)[C@H](Br)CC(C)C")]:
        mirror = product.replace("@@", "X").replace("@", "@@").replace("X", "@")
        check("S190 19.2", "anti enantiomer set", s, sorted(map(canon, [product, mirror])),
              lambda: sorted(p for g in k.predict_reaction(s, "Br2")["candidates"].products for p in g))
    for s, goal in [("CC(C)=C", "CC(C)(C)Cl"), ("CC/C=C/c1ccccc1", "CCCC(Cl)c1ccccc1"),
                    ("CC(C)C=C", "CC(C)C(Cl)C")]:
        reaction("S189 19.1", s, "HCl", goal, True, True)
    template("C556", "Nc1ccc(O)cc1", "aniline acetylation", "CC(=O)Nc1ccc(O)cc1")
    template("S232 23.1", "O=Cc1ccc(Br)cc1", "aldehyde dimethyl acetal formation", "COC(OC)c1ccc(Br)cc1")
    check("S232 23.1 R=Me", "guided protection through deprotection", "p-bromobenzaldehyde",
          [canon("CC(O)c1ccc(C=O)cc1")], lambda: guided("O=Cc1ccc(Br)cc1", [
              ("aldehyde dimethyl acetal formation", None), ("Grignard formation", None),
              ("Grignard acetaldehyde addition", None), ("dimethyl acetal hydrolysis", None)]))
    template("S232 23.2", "O=C1CCC(c2ccccc2)O1", "lactone hydrolysis", "O=C(O)CCC(O)c1ccccc1")
    reaction("C590", "FC(F)(F)c1ccccc1", "HNO3/H2SO4", "FC(F)(F)c1cccc([N+](=O)[O-])c1", True)
    template("S251 25.1", "CCOC(=O)C(CC=C)C(=O)OCC", "malonic ester alkylation",
             "CCOC(=O)C(CC=C)(CC=C)C(=O)OCC", "C=CCBr")
    for s, goal in [("CCCC=O", "CCCC=C(CC)C=O"), ("CC(=O)C(C)C", "CC(C)C(=O)C=C(C)C(C)C")]:
        check("S263-264 26.1", "guided aldol then dehydration", s, [canon(goal)],
              lambda: guided(s, [("aldol addition", s), ("aldol dehydration", None)]))
    for ref, goal, stock in [
        ("C722", "O=C(OCc1ccccc1)c1ccccc1", ["OCc1ccccc1", "O=C(Cl)c1ccccc1"]),
        ("C722", "Cc1cccc(C)c1NC(=O)c1ccc([N+](=O)[O-])cc1", ["Cc1cccc(C)c1N", "O=C(Cl)c1ccc([N+](=O)[O-])cc1"]),
        ("C723", "CC(=O)Nc1ccc(O)cc1", ["Nc1ccc(O)cc1", "CC(=O)Cl"]),
        ("S291 28.1", "CC(C)Nc1ccccc1", ["CC(C)=O", "Nc1ccccc1"]),
        ("S292 28.1", "COc1ccc(COC(C)(C)C)cc1", ["COc1ccc(CCl)cc1", "CC(C)(C)O"]),
    ]:
        check(ref, "stock plan and exact replay", (goal, stock), True, lambda: route(goal, stock))
    reaction("C877", "CC(=O)OC1C=CCCC1", "mCPBA", "CC(=O)OC1C2OC2CCC1", connectivity=True)
    check("S370 33.7 fixed alpha enantiomer", "face candidates, not ranking", "PhMgBr",
          sorted(canon(f"C[C@H]([C{tag}H](O)c1ccccc1)c1ccccc1") for tag in ("@", "@@")),
          lambda: sorted(k.acyclic_addition("C[C@H](C=O)c1ccccc1", "Br[Mg]c1ccccc1").candidate))
    template("C905 cis extension", "C=CC=C", "Diels-Alder", "O=C1OC(=O)[C@@H]2CC=CC[C@H]12", "O=C1OC(=O)C=C1")
    for ref, family, e, mode in [("C905", "cycloaddition", 6, "thermal"),
                                 ("S386 34.9", "cycloaddition", 4, "photochemical"),
                                 ("C937", "sigmatropic", 6, "thermal")]:
        check(ref, "symmetry allowed", (family, e, mode), True, lambda: k.pericyclic_rules(family, e, mode)["allowed"])
    template("C937", "C=COCC=C", "Claisen rearrangement", "O=CCCC=C")
    for reagent, goal in [("HBr", "CC(C)(C)Br"), ("HBr/ROOR", "CC(C)CBr")]:
        reaction("C998", "CC(C)=C", reagent, goal, True)
    check("C1098", "Pd ligand association", "PdL3 + L", 18,
          lambda: k.metal_cycle(coordination=3, electrons=16, steps=["association"]).iloc[-1].electrons)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    rows = run()
    path = Path(__file__).with_name("baseline.csv" if args.baseline else "results.csv")
    with path.open("x" if args.baseline else "w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["reference", "metric", "input", "expected", "actual", "status"])
        writer.writerows(rows)
    for book in "BCS":
        print(book, Counter(r[-1] for r in rows if r[0].startswith(book)))
