"""Separate, post-change exercises. Do not pool these with the paired comparison."""

import csv
from collections import Counter
from pathlib import Path

from rdkit import Chem

from run import canon, guided, k


def run():
    rows = []

    def check(ref, metric, goal, observed):
        rows.append([ref, metric, goal, observed, "match" if observed == goal else "review"])

    check("B548 11 worked", "cuprate substitution", ["CCC1CCCC1"],
          guided("BrCC1CCCC1", [("cuprate methyl substitution", None)]))
    check("B1067 22 R=ethyl", "hydrolysis both fragments", ["CCC(=O)O", "CO"],
          guided("CCC(=O)OC", [("ester hydrolysis", None)]))
    check("B1101 23 fragment", "nicotinamide ring", "aromatic",
          k.aromaticity("NC(=O)c1cccnc1", return_details=True)["classification"])
    glucose = k.formula_analysis("C6H12O6")["atoms"]["C"]
    pyruvate = k.formula_analysis(k.verify_smiles("CC(=O)C(=O)[O-]")["formula"].rstrip("-"))["atoms"]["C"]
    check("B1143 24 inferred", "pyruvates per glucose by C only", 2, glucose / pyruvate)
    for base, structure, formula in [
        ("adenine", "Nc1ncnc2[nH]cnc12", "C5H5N5"), ("guanine", "Nc1nc2[nH]cnc2c(=O)[nH]1", "C5H5N5O"),
        ("cytosine", "Nc1cc[nH]c(=O)n1", "C4H5N3O"), ("uracil", "O=c1cc[nH]c(=O)[nH]1", "C4H4N2O2"),
        ("thymine", "Cc1c[nH]c(=O)[nH]c1=O", "C5H6N2O2"),
    ]:
        check("B1191 26 inferred", base+" formula", formula, k.verify_smiles(structure)["formula"])
    for monomer, formula in [("C=C", "C2H4"), ("C=CCl", "C2H3Cl"), ("C=CC", "C3H6"),
                             ("C=Cc1ccccc1", "C8H8"), ("FC(F)=C(F)F", "C2F4"), ("C=CC#N", "C3H3N")]:
        check("B1219 27 inferred", monomer+" monomer formula", formula, k.verify_smiles(monomer)["formula"])
    for bonds in range(2, 8):
        for mode in ("thermal", "photochemical"):
            con = (bonds % 2 == 0) == (mode == "thermal")
            check("B1258 28.5 table28.1", f"{bonds} pi bonds {mode}", "conrotatory" if con else "disrotatory",
                  k.pericyclic_rules("electrocyclic", 2*bonds, mode)["motion"])

    e2 = k.trans_diaxial("BrC1CCCCC1", n=80)
    check("S168 17.8", "axial elimination", {"C1=CCCCC1"}, set(e2.query("leaving_group == 'axial'").product_or_reason))
    check("S168 17.8", "equatorial cannot eliminate", {"Flip required"},
          set(e2.query("leaving_group == 'equatorial'").product_or_reason))
    check("S168 17.8", "lowest energy leaving group", "equatorial", e2.iloc[0].leaving_group)
    chair = k.chair_analysis("O[C@H]1C[C@@H](Br)CCC1", n=60)
    check("S359 32.8", "cis-1,3 lowest chair", ["equatorial"]*2,
          chair.query("id == @chair.id.iloc[0] and element != 'H'").position.tolist())
    # E-stilbene: syn addition gives a racemic pair, anti addition gives the meso diol.
    start = "c1ccccc1/C=C/c1ccccc1"
    for label, steps, tags in [
        ("syn", ["dihydroxylation"], [("@", "@"), ("@@", "@@")]),
        ("anti", ["epoxidation", "epoxide hydrolysis"], [("@", "@@")]),
    ]:
        goals = sorted(canon(f"O[C{a}H](c1ccccc1)[C{b}H](O)c1ccccc1") for a, b in tags)
        check("S365 33.1", label+" diol set", goals, guided(start, [(x, None) for x in steps]))
    diene = "CO/C=C/C(O[Si](C)(C)C)=C"
    acceptor = "COC(=O)C1=CCC=CC1"
    target = "COC1C=C(O[Si](C)(C)C)CC2CC=CCC12C(=O)OC"
    da = k.reaction_outcomes(diene, "Diels-Alder", acceptor)
    for mode in ("outcomes", "major_outcomes"):
        structures = sorted({Chem.CanonSmiles(s, useChiral=False) for group in da[mode] for s in group})
        check("S377 34.1", mode+" connectivity", True,
              canon(target) in structures and (mode == "outcomes" or len(structures) == 1))
    vinyl = "C=C(OCC)OC(C(C)C)C=C(C)C"
    product = "CCOC(=O)CC(C)(C)C=CC(C)C"
    rearranged = guided(vinyl, [("Claisen rearrangement", None)])
    check("S392 35.2", "supplied vinyl ether connectivity", [canon(product)],
          [Chem.CanonSmiles(s, useChiral=False) for s in rearranged])
    check("S392 35.2", "trans geometry", [canon("CCOC(=O)CC(C)(C)/C=C/C(C)C")], rearranged)
    # The diagrams give A and the solution gives B and C. Test spectral clues separately.
    b = "CC(=O)CC(C)(C)C=O"
    c = "O=C1C=CC(C)(C)C1"
    check("S486 40.9", "B singlet integrations", [1, 2, 3, 6],
          sorted(k.predict_h_nmr(b).query("splitting == 's'").H.tolist()))
    check("S486 40.9", "C vinyl doublets", 2, len(k.predict_h_nmr(c).query("splitting == 'd' and H == 1")))
    for label, formula, peaks, ir, goal, alternatives in [
        ("B", "C7H12O2", [(9.4, "s", 1), (2.6, "s", 2), (2, "s", 3), (1, "s", 6)], [1730, 1710],
         b, ["CC(=O)CCCC(C)=O", "CC(=O)CC(C)CC=O", "CCC(=O)C(C)(C)C=O"]),
        ("C", "C7H10O", [(7.3, "d", 1), (6.8, "d", 1), (2.1, "s", 2), (1.15, "s", 6)], [1710],
         c, ["O=C1CC=CC(C)(C)1", "O=C1C=CCCCC1", "O=C1C=CCC(C)(C)1"]),
    ]:
        fit = k.solve_spectra(formula, peaks, ir=ir, candidates=alternatives+[goal])
        assert not fit["rejected"]
        check("S486 40.9", label+" assisted sole leader", [canon(goal)], fit["leaders"])
    return rows


if __name__ == "__main__":
    rows = run()
    with Path(__file__).with_name("extension.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["reference", "metric", "expected", "actual", "status"])
        writer.writerows(rows)
    print(Counter(r[-1] for r in rows))
    for r in rows:
        if r[-1] != "match":
            print(r)
