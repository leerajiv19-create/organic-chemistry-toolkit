"""Freeze manually transcribed requests before opening the exam key."""

import csv
from pathlib import Path

from rdkit import Chem
import organic_chemistry_toolkit as kit


CASES = [
    ("F19.1a", "CC1CO1", "epoxide methanol opening", None, ""),
    ("F19.1b", "CC1CO1", "NaOMe", None, "MeOH"),
    ("F19.1c", "CC1CO1", "Gilman", "CC[Cu-]CC", "THF"),
    ("F19.1d", "CC1CO1", "RLi", "CC(C)(C)[Li]", "THF"),
    ("F19.1e", "CC1(OS(=O)(=O)C(F)(F)F)CCCCC1", "NaOMe", None, "MeOH"),
    ("F19.1f", "CC1(OS(=O)(=O)C(F)(F)F)CCCCC1", "KOtBu", None, "tBuOH"),
    ("F19.1g", "C1=CCCCC1", "CHCl3/NaOtBu", None, ""),
    ("F19.1h", "CCCO", "Jones", None, ""),
    ("F19.1i", "CCCO", "PCC", None, "CH2Cl2"),
    ("F19.1j", "CCCO", "TsCl", None, "pyridine"),
    ("B16.54a", "CCC=O", "EtOH/H+", None, "EtOH"),
    ("B16.54b", "O=C(Cl)c1ccccc1", "Gilman", "CCC[Cu-]CCC", ""),
    ("B16.54c", "CCC(C)=O", "NaBH4", None, ""),
    ("B16.54d", "CCC(=O)CC", "cyanohydrin formation", None, ""),
    ("B16.54e", "CCCC(=O)OCC", "LiAlH4", None, ""),
    ("B16.54f", "CCCC(C)=O", "ethylene glycol/H+", None, ""),
    ("B16.54g", "O=C1C(C)=CCCC1", "cyanohydrin formation", None, ""),
    ("B16.54h", "N#CC1CCCCC1", "H2/Raney Ni", None, ""),
]


def predict(case, substrate, reagent, partner, solvent):
    assert Chem.MolFromSmiles(substrate) and (not partner or Chem.MolFromSmiles(partner))
    groups = favored = ()
    if reagent in kit.reaction_registry:
        result = kit.reaction_outcomes(substrate, reagent, partner)
        groups, favored = result["outcomes"], result["major_outcomes"]
        status = "template"
    else:
        try:
            result = kit.predict_reaction(substrate, reagent, second=partner, solvent=solvent,
                                          enumerate_faces=True)
        except ValueError as exc:
            status = str(exc)
        else:
            groups, favored = result["candidates"].products, result["favored_groups"]
            status = result["status"]

    def encode(values):
        return "|".join(sorted({".".join(sorted(group)) for group in values}))

    return case, substrate, reagent, partner, solvent, status, encode(groups), encode(favored)


if __name__ == "__main__":
    predictions = [predict(*r) for r in CASES]
    with Path(__file__).with_name("blind-first.csv").open("x", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow("case substrate reagent partner solvent status candidates favored".split())
        writer.writerows(predictions)
