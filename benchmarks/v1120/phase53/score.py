"""Grade frozen answers against the matching MIT solution diagrams."""
import csv
import json
import sys

from rdkit import Chem

from freeze import HERE, verify

PRODUCTS = {
    "2b": "C[C@H]1[C@@H](N=[N+]=[N-])CCC1",
    "7a": "C[C@H]1C=CCCC1",
    "7b": r"CC(C)/C(C)=C\CC",
}
AROMATIC = {"10.2": False, "10.3": True, "10.4": False, "10.5": True, "10.6": True}


def grade():
    first = verify()
    held = json.loads((HERE / "screen.json").read_text())["hold"]
    if set(first) - set(held) != PRODUCTS.keys() | AROMATIC.keys():
        raise ValueError("Cohort mismatch")
    for item, smiles in PRODUCTS.items():
        expected = [Chem.MolToSmiles(Chem.MolFromSmiles(smiles))]
        row = first[item]
        yield (item, expected[0], row["status"], int(expected in row["candidates"]),
               int(row["favored"] == [expected]), "")
    for item, aromatic in AROMATIC.items():
        label = first[item]
        answer = {"aromatic": True, "antiaromatic": False, "nonaromatic": False}.get(label)
        yield (item, "yes" if aromatic else "no", label, "", "", int(answer == aromatic))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "key", "status", "exact_candidate", "sole_exact_favored", "aromatic_binary"])
    writer.writerows(grade())
