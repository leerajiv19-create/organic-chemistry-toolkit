"""Offline evaluation against the three screened Wamser diagrams."""
import hashlib
import json
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
LOCK = "74624346c7647625f9164e32de39aa64dbd010e1c37ab3afa567037df01de892"
EXPECTED = {
    "E1_3a": ["OC1CCCCC1", "OCc1ccccc1"],
    "E2_4a": ["Cc1ccc([N+]#N)cc1"],
    "FE2_2c": ["CC1(O)CCC1"],
}


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def group(products):
    return sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)
                  for s in products)


def main():
    for name, sha in {"lock.json": LOCK, **load("lock.json")["frozen"]}.items():
        if hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != sha:
            raise ValueError(name)
    results = load("first.json")
    if results.keys() - load("screen.json")["hold"].keys() != EXPECTED.keys():
        raise ValueError("Unexpected assessment membership")
    included = equal = favored = 0
    for k, products in EXPECTED.items():
        target = group(products)
        candidates = list(map(group, results[k]["candidates"]))
        favorites = list(map(group, results[k]["favored"]))
        included += target in candidates
        equal += candidates == [target]
        if k.startswith("F"):
            favored += favorites == [target]
        print(k, "included:", target in candidates, "candidates:", candidates, "favored:", favorites)
    print(f"Included {included}/3; equal {equal}/3; sole favored {favored}/1; stereo N/A")


if __name__ == "__main__":
    main()
