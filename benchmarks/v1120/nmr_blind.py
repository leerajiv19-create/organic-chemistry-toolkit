"""Bruice 14.44. Rounded graph readings; omit TMS. Fixed constitutional shortlists."""

import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import solve_spectra


INPUTS = [
    ("a", "C11H22O", [210, 42, 32, 24, 21, 12],
     ["C"*i + "C(=O)" + "C"*(10-i) for i in range(6)]),
    ("b", "C8H9Br", [142, 131, 129, 119, 28, 15],
     ["CCc1ccccc1Br", "CCc1cccc(Br)c1", "CCc1ccc(Br)cc1",
      "CC(Br)c1ccccc1", "BrCCc1ccccc1", "Cc1ccc(CBr)cc1", "Cc1cc(Br)cc(C)c1"]),
    ("c", "C6H10O", [212, 36, 25],
     ["O=C1CCCCC1", "CC1CCCC1=O", "CC1CCC(=O)C1", "O=CC1CCCC1", "CC(=O)C1CCC1",
      "CC1(C)CC(=O)C1", "C=CCCC(C)=O"]),
    ("d", "C6H12", [131, 26, 14],
     ["C=CCCCC", "CC=CCCC", "CCC=CCC", "CC(C)=C(C)C", "CC(C)=CCC", "C=C(C)CCC",
      "CC=C(C)CC", "C1CCCCC1", "CC1CCCC1", "CC1CC(C)C1"]),
]


def predict():
    for label, formula, peaks, pool in INPUTS:
        assert all(CalcMolFormula(Chem.MolFromSmiles(s)) == formula for s in pool)
        report = solve_spectra(formula, c_nmr=peaks, candidates=pool)
        yield label, formula, len(pool), "|".join(sorted(report["leaders"]))


if __name__ == "__main__":
    rows = list(predict())
    print(rows)
    with Path(__file__).with_name("nmr-first.csv").open("x", newline="", encoding="utf8") as f:
        csv.writer(f).writerows([("part", "formula", "pool", "leaders"), *rows])
