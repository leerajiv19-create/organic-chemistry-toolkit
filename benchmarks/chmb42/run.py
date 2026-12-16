"""CHMB42 Winter midterm, tutorial and lecture probes. No PDFs uploaded or needed to rerun."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as octk


def run(online):
    rows = []

    def record(source, mode, expected, observed, ok=None):
        if ok is None:
            ok = observed == expected
        rows.append([source, mode, expected, observed, "match" if ok else "review"])

    benzene = "c1ccccc1"
    nitro = "O=[N+]([O-])c1ccccc1"
    for ref, target in [("2013 Q15", "O=C(O)c1ccc([N+](=O)[O-])cc1"), ("2025 Q4", "Oc1cccc(Br)c1")]:
        plan = octk.plan_retrosynthesis(target, [benzene], stock_only=True, max_steps=5,
                                        max_nodes=150, show=False)
        available = {benzene}
        trace = []
        if plan["found"]:
            for step in plan["steps"].query("route == 1").itertuples():
                replay = octk.reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
                if (not set(step.inputs) <= available or replay["blocked"] or replay["hit_match_cap"]
                        or replay["invalid_outcomes"] or not any(step.product in g for g in replay["outcomes"])):
                    break
                available.add(step.product)
                trace.append(f"{step.reaction} -> {step.product} ({step.selectivity})")
        record(ref, "autonomous route", target, "; ".join(trace) or plan["status"],
               plan["status"] == "stock matched" and Chem.CanonSmiles(target) in available)

    if hasattr(octk, "solve_synthesis_puzzle"):
        puzzle = octk.solve_synthesis_puzzle([benzene, nitro, "Nc1ccccc1", "N#[N+]c1ccccc1"], ["?"] * 3)
        reagents = puzzle["steps"].reagent.tolist()
    else:
        reagents = "solver unavailable"
    record("2025 Q3d", "missing reagents", ["HNO3/H2SO4", "Fe/HCl", "NaNO2/HCl"],
           reagents)

    profiles = set(octk.reagent_reference().reagent)
    for ref, start, reagents, goal in [
        ("2013 Q14b", benzene, ["EtCOCl/AlCl3", "NH2NH2/KOH/heat"], "CCCc1ccccc1"),
        ("2013 Q14c", benzene, ["EtCl/AlCl3", "KMnO4/heat"], "O=C(O)c1ccccc1"),
        ("2013 Q16 product", benzene, ["CH3COCl/AlCl3"], "CC(=O)c1ccccc1"),
        ("2025 Q3b", "Cc1ccccc1", ["Br2/hv", "NaCN"], "N#CCc1ccccc1"),
        ("2025 Q3e", nitro, ["Br2/FeBr3"], "O=[N+]([O-])c1cccc(Br)c1"),
        ("Tutorial 1 Q3", benzene, ["Br2/FeBr3"], "Brc1ccccc1"),
    ]:
        missing = sorted(set(reagents) - profiles)
        if missing:
            record(ref, "product inclusion", goal, f"missing profiles: {missing}", False)
            if ref == "2025 Q3e":
                record(ref, "sole favored", (Chem.CanonSmiles(goal),), "profile unavailable", False)
            continue
        pool = {start}
        for reagent in reagents:
            reports = [octk.predict_reaction(s, reagent) for s in sorted(pool)]
            pool = {s for r in reports if r["status"] != "incomplete"
                    for group in r["candidates"].products for s in group}
        record(ref, "product inclusion", goal, sorted(pool), Chem.CanonSmiles(goal) in pool)
        if ref == "2025 Q3e":
            record(ref, "sole favored", (Chem.CanonSmiles(goal),), reports[0]["favored"])

    for ref, start, reactions, goal in [
        ("2013 Q14d", "Brc1ccccc1", [("Gilman substitution", "CCC[Cu-]CCC")], "CCCc1ccccc1"),
        ("2013 Q14e", benzene, [("aromatic sulfonation", None), ("aromatic desulfonation", None)], benzene),
        ("2025 Q3b guided", "Cc1ccccc1", [("benzylic bromination", None), ("halide to nitrile", None)],
         "N#CCc1ccccc1"),
        ("2025 Q3c after rearrangement", "CC(C)c1ccccc1", [("benzylic oxidation", None)], "O=C(O)c1ccccc1"),
        ("Lecture 10 p8", "CCOC(=O)CC", [("Claisen condensation", "CCOC(=O)CC")], "CCOC(=O)C(C)C(=O)CC"),
        ("Lecture 6 p21 hydrolysis", "CC(=O)Cl", [("acid chloride hydrolysis", None)], "CC(=O)O"),
    ]:
        pool = {start}
        for rx, partner in reactions:
            pool = {s for x in pool for group in octk.reaction_outcomes(x, rx, partner)["outcomes"] for s in group}
        record(ref, "guided template", goal, sorted(pool), Chem.CanonSmiles(goal) in pool)
    acetyl = octk.reaction_outcomes("CC(C)c1ccccc1", "Friedel-Crafts acetylation")
    record("2025 Q5 acetyl chloride proxy", "sole major", [("CC(=O)c1ccc(C(C)C)cc1",)],
           acetyl["major_outcomes"])

    for option, start, partner in [
        ("A", "CC(=O)C1CCCC1", "CC[Mg]Br"), ("B", "CCC(=O)C1CCCC1", "C[Mg]Br"),
        ("C", "CCC(C)=O", "Br[Mg]C1CCCC1"), ("D", "CCOC(C)=O", "C[Mg]Br"),
    ]:
        groups = octk.predict_reaction(start, "Grignard", second=partner)["candidates"].products
        record("Lecture 7,8 p24 " + option, "target present", option != "D",
               any(Chem.CanonSmiles("CCC(C)(O)C1CCCC1") in g for g in groups))

    if online:
        for ref, name, goal in [
            ("2013 Q13a", "m-nitrophenol", "Oc1cccc([N+](=O)[O-])c1"),
            ("2013 Q13b", "p-aminobenzoic acid", "Nc1ccc(C(=O)O)cc1"),
            ("2025 Q2a", "m-isopropyl aniline", "CC(C)c1cccc(N)c1"),
            ("2025 Q2b", "o-nitrotoluene", "Cc1ccccc1[N+](=O)[O-]"),
        ]:
            record(ref, "PubChem lookup", Chem.CanonSmiles(goal), Chem.MolToSmiles(octk.molecule(name)))

    for ref, s, count in [
        ("2013 Q7", "CC(=O)c1ccc(C)cc1", 4), ("2025 Q12", "Brc1cccc(Br)c1", 3),
        ("Lecture 5 p12a", "COCCOC", 2), ("Lecture 5 p12b", "CCOc1ccc(OCC)cc1", 3),
    ]:
        record(ref, "1H count", count, len(octk.predict_h_nmr(s)))
    for ref, s, index in [("2013 Q8", "FCCCCCBr", 1), ("2025 Q13", "CCCOC(C)C", 4)]:
        signals = octk.predict_h_nmr(s)
        record(ref, "most downfield atom", [index], [i for a in signals[signals.ppm == signals.ppm.max()].atoms for i in a])
    for ref, s, index, expected in [
        ("2013 Q9", "CCOc1ccccc1", 0, "t"), ("2025 Q14 simplified", "CC(C)(C)CC(O)C", 4, "d")
    ]:
        record(ref, "first-order splitting", expected,
               next(x.splitting for x in octk.predict_h_nmr(s).itertuples() if index in x.atoms))

    for ref, formula, peaks, carbons, ir, goal, others in [
        ("2013 Q10", "C3H5Cl3", [(1.70, "d", 3), (4.32, "m", 1), (5.85, "d", 1)], None, None,
         "CC(Cl)C(Cl)Cl", ["CCC(Cl)(Cl)Cl", "CC(Cl)(Cl)CCl", "ClCCC(Cl)Cl", "ClCC(Cl)CCl"]),
        ("2013 Q11", "C6H15N", [(2.5, "q", 6), (1, "t", 9)], [47, 12], None,
         "CCN(CC)CC", ["CCCCCCN", "CCCNCCC", "CC(C)NC(C)C", "CCCCN(C)C"]),
        ("2025 Q15", "C15H14O", [(2.1, "t", 2), (2.4, "t", 2), (7.5, "m", 10)], None, None,
         "O=C(CCc1ccccc1)c1ccccc1", ["O=C(Cc1ccccc1)Cc1ccccc1", "CC(=O)C(c1ccccc1)c1ccccc1",
                                   "O=CCC(c1ccccc1)c1ccccc1", "O=CC(Cc1ccccc1)c1ccccc1"]),
        ("2025 Q16", "C8H10O", [(7.2, "m", 5), (4.15, "exchange", 1), (3.7, "t", 2), (2.7, "t", 2)],
         [140.2, 128.4, 127.9, 125.7, 68.5, 44.6], [3350, 1600], "OCCc1ccccc1",
         ["CC(O)c1ccccc1", "CCOc1ccccc1", "COCc1ccccc1", "CCc1ccc(O)cc1", "Cc1ccc(CO)cc1"]),
    ]:
        try:
            auto = octk.solve_spectra(formula, peaks, carbons, ir)
        except ValueError as error:
            if "Auto search" not in str(error):
                raise
            record(ref, "no candidate list", goal, "outside auto scope", False)
        else:
            record(ref, "no candidate list", goal,
                   f'{auto["leaders"]} / {auto["searched"]}; {auto["status"]}; {auto["scope"]}',
                   auto["leaders"] == [Chem.CanonSmiles(goal)])
        r = octk.solve_spectra(formula, peaks, carbons, ir, candidates=[*others, goal])
        assert not r["rejected"] and r["searched"] == len(others) + 1
        record(ref, "supplied shortlist", Chem.CanonSmiles(goal),
               f'{r["leaders"]} / {r["searched"]}; {r["status"]}', r["leaders"] == [Chem.CanonSmiles(goal)])

    for ref, bands, options, expected in [
        ("2013 Q4", [3320, 2950, 1050], ["CCC=C", "CCCCO", "C=CCCO", "CCCC(=O)O", "CCCOC"], "B"),
        ("2013 Q6", [2950, 2820, 2720, 1725], ["O=C1CCCCC1", "O=CCc1ccccc1", "NC(=O)c1ccccc1",
                                             "CCC(C)C=O", "CCC(N)=O"], "D"),
        ("2025 Q11", [3050, 2820, 2720, 1725, 1600], ["O=C1C=CCC1", "CC(=O)Oc1ccccc1",
                                                        "COC(=O)c1ccccc1", "C#CC(C)(C)C", "O=CCc1ccccc1"], "E"),
    ]:
        hits = [letter for letter, s in zip("ABCDE", options) if octk.ir_compare(bands, s)["unassigned"].empty]
        record(ref, "IR positive bands only", [expected], hits)
    def regions(s):
        # A probe below the table's lowest band leaves all expected regions visible.
        bands = octk.ir_compare([400], s)["not_observed"]
        return dict(bands.itertuples(index=False, name=None))

    pairs = [("CCCCC=O", "CCCCCO"), ("CCCC=C", "CCCCCO"), ("CCCC(C)=O", "CCC(=O)CC"),
             ("CCCC#C", "CCC#CC"), ("CCCC#C", "CCCC=C")]
    record("2025 Q9", "identical IR regions", ["C"],
           [letter for letter, (a, b) in zip("ABCDE", pairs) if regions(a) == regions(b)])
    for ref, structures, expected in [
        ("2013 Q5", ["O=C1OCCC1", "O=C1OCC=C1", "O=C1OC=CC1"], "BAC"),
        ("2025 Q10", ["O=C1OCCCC1", "O=C1NCCCC1", "O=C1CCCCC1"], "BCA"),
        ("Lecture 4 p20", ["O=C1CCCCC1", "O=C1C(F)CCCC1", "O=C1C(F)(F)CCCC1",
                           "O=C1C(Cl)CCCC1", "O=C1C(Cl)(Cl)CCCC1"], "C"),
    ]:
        ranges = [next(v for k, v in regions(s).items() if "C=O" in k) for s in structures]
        centers = dict(zip("ABCDE", [sum(map(int, band.split("–"))) / 2 for band in ranges]))
        if len(expected) == 1:
            order = "".join(k for k, v in centers.items() if v == max(centers.values()))
        else:
            order = "".join(sorted(centers, key=centers.get)) if len(set(centers.values())) == 3 else "tie"
        record(ref, "IR midpoint proxy", expected, f"{order}: {ranges}", order == expected)

    for ref, s, nominal in [
        ("2013 Q2 and 2025 Q7", "COCCCC", 88), ("MS tutorial Q2", "CC(C)CCCC", 100),
        ("MS tutorial Q3", "COCCC", 74), ("MS tutorial Q4", "CCN(C)C", 73),
        ("Lecture 3 p17 candidate", "CC=O", 44), ("2025 Q16", "OCCc1ccccc1", 122),
    ]:
        record(ref, "proposed structure nominal M", nominal, int(octk.isotope_pattern(s, show=False).nominal_mass.iloc[0]))
    bromine = octk.isotope_pattern("CCCCBr", show=False)
    pair = dict(zip(bromine.nominal_mass, bromine.relative.round(2)))
    record("2013 Q3A", "isotope pair", "136 and 138 near equal", str({m: pair.get(m) for m in [136, 138]}),
           0.9 < pair.get(138, 0) / pair[136] < 1.1)
    envelope = octk.isotope_pattern("O=C1CCCC1", show=False)
    observed = list(envelope.relative[:3].round(2))
    record("2013 Q1", "proposed C5H8O envelope", [100, 5.6, 0.4], observed,
           envelope.nominal_mass.iloc[0] == 84 and abs(observed[1]-5.6) < .2 and abs(observed[2]-.4) < .1)
    percentages = {k: round(v, 2) for k, v in octk.formula_analysis("C6H15N")["mass_percent"].items()}
    record("2013 Q11", "proposed formula percentages", {"C": 71.22, "H": 14.94, "N": 13.84}, percentages)

    for ref, s, expected in [
        ("2025 Q1a / Tutorial 1 Q2b / 2013 Q12c", "[CH+]1C=CC=CC=C1", True),
        ("2025 Q1b", "C1=CC=CC=CC=C1", False), ("2025 Q1c", "[CH+]1C=C1", True),
        ("2025 Q1d", "C1=CC=C1", False), ("2025 Q1e / Tutorial 1 Q2a", "[CH-]1C=CC=C1", True),
        ("Lecture 1 p16 II / 2013 Q12d", "c1ccc2ccccc2c1", True),
        ("Tutorial 1 Q1a", "C1=CC=CC=CC=CC=C1", False),
        ("Tutorial 1 Q1b", "C1=CC=C2C=CC=C2C=C1", True), ("Tutorial 1 Q1c", "O=C1C=CC=CC1", False),
        ("Tutorial 1 Q1d", "o1cncc1", True), ("Tutorial 1 Q2c", "[CH-]1C=C1", False),
        ("Tutorial 1 Q2d", "[nH]1c[nH+]cc1", True),
    ]:
        octk.aromaticity(s)
        record(ref, "aromatic flag only", expected, any(a.GetIsAromatic() for a in octk.molecule(s).GetAtoms()))
    options = ["CCOc1ccccc1", "Oc1ccccc1", benzene, "CC(=O)Nc1ccccc1", "Cc1ccccc1"]
    record("Lecture 2 p27", "activation proxy", [3], [i for i, s in enumerate(options, 1)
           if not any(d[2] == "activating" for d in octk.aromatic_directing(s, return_details=True)["directors"])])
    for ref, options, expected in [
        ("Lecture 9 p10", ["CC=O", "CC(C)=O", "CC(=O)CC(C)=O", "CCC#N", "CC"], [3, 1, 2, 4, 5]),
        ("Lecture 11 p13", ["CN", "CCC[NH3+]", "[NH3+]c1ccccc1", "c1cc[nH+]cc1", "C1C=[NH+]c2ccccc21"], [5]),
    ]:
        sites = octk.compare_acidity(options).groupby("compound").midpoint.min()
        values = [sites.get(s) for s in options]
        complete = None not in values and len(set(values)) == len(values)
        record(ref, "acidity order", expected, values, complete and
               sorted(range(1, 6), key=lambda i: values[i-1])[:len(expected)] == expected)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--online", action="store_true", help="Resolve four chemical names via PubChem.")
    parser.add_argument("--preview", action="store_true", help="Use the local 1.6.0 preview output label.")
    parser.add_argument("--extended", action="store_true", help="Save Phase 7 results separately.")
    args = parser.parse_args()
    if args.extended and not args.preview:
        parser.error("Use --preview --extended for the extended checkout.")
    label = "1.6.0-preview" if args.preview else octk.__version__
    if args.extended:
        label += "-extended"
    elif args.preview and "fragments" in octk.mass_spec.__code__.co_varnames:
        parser.error("Use --preview --extended to preserve the original preview.")
    if label == "1.5.0" and hasattr(octk, "solve_synthesis_puzzle"):
        parser.error("Development checkout detected. Use --preview to protect the published baseline.")
    if args.preview and not hasattr(octk, "solve_synthesis_puzzle"):
        parser.error("Point PYTHONPATH at src before running --preview.")
    print(label, octk.__file__, len(octk.reaction_registry), "templates")
    rows = run(args.online)
    prefix = "results" if args.online else "offline-results"
    path = Path(__file__).with_name(f"{prefix}-{label}.csv")
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["source", "measure", "expected", "observed", "status"])
        writer.writerows(rows)
    print(Counter(row[-1] for row in rows))
    for row in rows:
        if row[-1] != "match":
            print(*row)
