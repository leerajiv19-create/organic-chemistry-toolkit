"""Post-key checks of the selected CU 3311 questions; no toolkit predictions."""

from collections import Counter
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from score import KEY, score


def atoms(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return Counter("D" if atom.GetAtomicNum() == 1 and atom.GetIsotope() == 2
                   else atom.GetSymbol() for atom in mol.GetAtoms())


def change(start, product):
    counts = atoms(product)
    counts.subtract(atoms(start))
    return {k: v for k, v in counts.items() if v}


def check():
    rows = json.loads(Path(__file__).with_name("predictions.json").read_text())
    exams = {r["case"]: r for r in rows if r["case"].startswith(("S15.", "F17."))}
    water = dict(H=2, O=1)
    elimination = dict(H=-1, Br=-1)
    # Net changes to the organic substrate only; alternatives follow key order.
    expected = {
        "S15.1a": [water, water], "S15.1b": [dict(D=2)] * 2,
        "S15.1c": [dict(O=4)], "S15.1d": [water, water], "S15.1e": [water, water],
        "F17.2a": [dict(H=-1, I=-1)], "F17.2b": [dict(H=-1, I=-1)],
        "F17.6a": [dict(Br=-1, C=1, H=3, O=1), elimination],
        "F17.6b": [elimination], "F17.6c": [dict(Br=-1, Cl=1), elimination],
        "F17.6d": [elimination], "F17.6e": [elimination, dict(Br=-1, C=3, H=7, O=1)],
    }
    assert exams.keys() == expected.keys()
    disputed = []
    for case, row in exams.items():
        products = KEY[case].split("|")
        changes = [change(row["substrate"], p) for p in products]
        if changes != expected[case]:
            disputed.append(case)
        print(case, [CalcMolFormula(Chem.MolFromSmiles(p), separateIsotopes=True)
                     for p in products], changes)
    assert disputed == ["S15.1a"]
    # The same alkene gives a Markovnikov alcohol in part d as well.
    assert exams["S15.1a"]["substrate"] == exams["S15.1d"]["substrate"]
    for p in KEY["S15.1d"].split("|"):
        assert change(exams["S15.1a"]["substrate"], p) == water
    for label, replacement in (("Literal", KEY["S15.1a"]), ("Retained methyl", KEY["S15.1d"])):
        scores = [score(r, replacement if k == "S15.1a" else KEY[k]) for k, r in exams.items()]
        print(label, {metric: sum(bool(s[metric]) for s in scores)
                      for metric in ("included", "set_equal", "stereo_included", "stereo_set")})


if __name__ == "__main__":
    check()
