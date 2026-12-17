"""Reconstruct the 22 supersets; check exact groups, path multiplicity and net inventory."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

from compare_workups import load
from f15_score import canonical, load as records
from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit.electron_flow import _donors


# Bruice 8e printed pages. These are literature annotations, never prediction inputs.
TEXTBOOK_MINOR = {("f16", "1a", "CC1CCCCC1Br"): 242,
                  ("s18", "13a", "CC(C)C(C)Cl"): 242,
                  ("s18", "13d", "CC(C)C(C)Br"): 248}


def indexed(name):
    return {r["case"]: r for r in records(name)}


def cases():
    baseline = load("workups-fall.csv", "workups-spring.csv", "f13_workups_scores.csv", "f14_arrows_scores.csv")
    assert len(baseline) == 78
    keys = {p: indexed(name) for p, name in (
        ("f13", "f13_key.csv"), ("f14", "f14_key.csv"), ("f16", "f16_key.csv"),
        ("3371", "exam_extended_key.csv"), ("s18", "exam_key.csv"))}
    keys["f15"] = {k: v for i in (1, 2, 3) for k, v in indexed(f"f15_exam{i}.csv").items()}
    conditions = dict(keys)
    conditions.update(f15=indexed("f15_pathways_dashboard.csv"), s18=indexed("exam-pathways-dashboard.csv"))
    conditions["3371"] = indexed("exam-pathways-transfer.csv")
    conditions["f16"] = {r["paper"][-1] + chr(96+int(r["row"])): r
                         for r in records("f16_pathways_scan.csv") if int(r["row"])}
    for (panel, case), old in baseline.items():
        if old["included"] != "1" or old["full_exact"] != "0":
            continue
        ref = keys[panel][case]
        data = conditions[panel][case]
        yield panel, case, ref.get("input") or ref["substrate"], data, {
            canonical(s) for s in ref["products"].split(";")}, old


def inventory(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert not Chem.GetFormalCharge(mol) and not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    return Counter(a.GetSymbol() for a in mol.GetAtoms())


def check_balance(start, end, reagent):
    # Independent net changes in the drawn organic species; counterions and
    # leaving groups are not drawn in these particular answer boxes.
    additions = {
        "HCl": [dict(H=1, Cl=1)], "HBr": [dict(H=1, Br=1)],
        "H2O/H+": [dict(H=2, O=1)], "ICH2ZnI/ether": [dict(C=1, H=2)],
        "Br2": [dict(Br=2), dict(C=1, H=3, Br=1, O=1)], "Cl2": [dict(H=1, O=1, Cl=1)],
        "Br2/FeBr3": [dict(H=-1, Br=1)], "NaOMe": [dict(H=-1, Br=-1)],
        "NaOEt": [dict(H=-1, Br=-1)], "EtOH": [dict(C=2, H=5, O=1, Br=-1), dict(H=-1, Br=-1)],
        "primary amine/H+": [dict(C=1, H=3, N=1, O=-1)]}
    delta = inventory(end)
    delta.subtract(inventory(start))
    key = "HCl" if reagent.startswith("HCl") else "HBr" if reagent == "HBr/ROOR" else reagent
    assert any(delta == Counter(change) for change in additions[key]), (start, end, delta)


def replay(substrate, reagent, solvent, partner, candidates):
    if reagent not in _donors:
        return {}
    report = generate_mechanism(substrate, reagent, solvent, second=partner or None, show=False)
    assert report["candidates"].products.tolist() == candidates.products.tolist()
    counts = Counter()
    for path, steps in report["steps"].groupby("path"):
        assert steps.verified.all() and steps.after.tolist()[:-1] == steps.before.tolist()[1:]
        product, = candidates.iloc[path-1].products
        assert canonical(product) in {canonical(s) for s in steps.after.iloc[-1].split(".")}
        counts[canonical(product)] += 1
    assert sum(counts.values()) == len(candidates)
    return counts


def mirror(smiles):
    mol = Chem.MolFromSmiles(smiles)
    for atom in mol.GetAtoms():
        atom.InvertChirality()
    return Chem.MolToSmiles(mol)


def check_mirror(substrate, reagent, solvent, partner, candidates):
    if mirror(substrate) == canonical(substrate):
        return
    opposite = predict_reaction(mirror(substrate), reagent, solvent, second=partner or None)
    expected = Counter((mirror(r.products[0]), r.rank, r.assessment) for r in candidates.itertuples())
    observed = Counter((r.products[0], r.rank, r.assessment) for r in opposite["candidates"].itertuples())
    assert expected == observed, (substrate, expected, observed)


def audit():
    for panel, case, substrate, data, expected, old in cases():
        reagent = data.get("profile") or data["reagent"]
        solvent, partner = data["solvent"], data.get("partner", "")
        report = predict_reaction(substrate, reagent, solvent, second=partner or None)
        check_mirror(substrate, reagent, solvent, partner, report["candidates"])
        replays = replay(substrate, reagent, solvent, partner, report["candidates"])
        paths = defaultdict(list)
        for row in report["candidates"].itertuples():
            product, = row.products
            check_balance(substrate, product, reagent)
            paths[canonical(product)].append(row)
        assert expected < paths.keys(), (panel, case)
        preferred = {canonical(s) for s, in report["favored_groups"]}
        assert bool(preferred) == bool(int(old["ranked"]))
        assert (preferred == expected) == bool(int(old["favored_exact"]))
        visible = {canonical(s) for s in old.get("displayed", old.get("manual_products", "")).split(";")}
        shown = preferred if preferred and old.get("major_requested") == "1" else set(paths)
        assert visible == shown and (visible == expected) == bool(int(old["picker_exact"]))
        for product, rows in sorted(paths.items()):
            variants = {Chem.MolToSmiles(m) for m in EnumerateStereoisomers(Chem.MolFromSmiles(product))}
            assert all(r.assessment != "not assessed" for r in rows)
            # Preserve input atom order for C[i] in the explanations.
            yield dict(panel=panel, case=case, substrate=substrate, reagent=reagent, solvent=solvent,
                       partner=partner, product=product, keyed=int(product in expected), displayed=int(product in visible),
                       textbook_minor_page=TEXTBOOK_MINOR.get((panel, case, product), ""),
                       paths=len(rows), replayed=replays.get(product, 0), stereo_completions=len(variants),
                       path_numbers="; ".join(str(r.Index+1) for r in rows),
                       templates="; ".join(r.template for r in rows),
                       mechanisms="; ".join(r.mechanism for r in rows),
                       selectivity="; ".join(r.selectivity for r in rows),
                       verification="; ".join(r.verification for r in rows),
                       rank="; ".join(dict.fromkeys(r.rank for r in rows)),
                       assessment="; ".join(dict.fromkeys(r.assessment for r in rows)),
                       reason=" ".join(dict.fromkeys(r.assessment_reason for r in rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = list(audit())
    extras = [r for r in results if not r["keyed"]]
    assert len({(r["panel"], r["case"]) for r in extras}) == 22
    assert sum(bool(r["textbook_minor_page"]) for r in extras if r["assessment"] == "minor candidate") == 3
    print(len(results), "case/product pairs;", len(extras), "extras from", sum(r["paths"] for r in extras),
          "paths;", sum(r["displayed"] for r in extras), "extras displayed")
    print(Counter(r["assessment"] for r in extras))
    print("Replayed extra paths:", sum(r["replayed"] for r in extras))
    print("Extras admitting multiple stereo completions:", sum(r["stereo_completions"] > 1 for r in extras))
    if args.output:
        with args.output.open("x", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
