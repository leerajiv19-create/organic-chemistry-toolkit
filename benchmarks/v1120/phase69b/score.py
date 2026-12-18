"""Offline scoring against the single product drawn on printed p.483."""
import hashlib
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

HERE = Path(__file__).resolve().parent
LOCK = "dea515c5f652e378e33862ab59939649bf29656e51ef3bce4ec726e73eab7a5e"
EXPECTED = {"6.6": (("C=C1CCOC1=O",),)}


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def verify():
    for name, sha in {"lock.json": LOCK, **load("lock.json")["frozen"]}.items():
        data = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(name)
    results = load("first.json")
    assert results.keys() == EXPECTED.keys() and not load("screen.json")["hold"]
    mol = Chem.MolFromSmiles(EXPECTED["6.6"][0][0])
    assert CalcMolFormula(mol) == "C5H6O2" and not Chem.GetFormalCharge(mol)
    assert not Chem.FindPotentialStereo(mol)
    assert mol.HasSubstructMatch(Chem.MolFromSmarts("O=C1OCCC1=[CH2]"))
    return results


def groups(rows):
    return {tuple(sorted(Chem.MolToSmiles(m) for s in row
                         for m in Chem.GetMolFrags(Chem.MolFromSmiles(s), asMols=True)))
            for row in rows}


def score(results):
    for key, expected in EXPECTED.items():
        target = groups(expected)
        candidates = groups(results[key]["candidates"])
        favored = groups(results[key]["favored"])
        print(key, "candidate groups:", sorted(candidates), "favored:", sorted(favored))
        print(f"Inclusion {int(target <= candidates)}/1; exact set {int(target == candidates)}/1;"
              f" sole favored {int(target == favored)}/1; stereo N/A")


if __name__ == "__main__":
    score(verify())
