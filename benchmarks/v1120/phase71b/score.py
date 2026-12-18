"""Post-freeze comparison with each first drawn retrosynthetic intermediate."""
import json
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXPECTED = {
    "1": "CC(=O)C(CC(=O)OCC)(C(=O)OCC)CCC(C)=O",
    "14": "COc1ccc(OC)c(C(O)(CC(=O)OC)CCC(=O)O)c1",
    "24": "O=C1C[C@H](CO)[C@H](CO)C1",
    "34": "O=CC1(CC(C)=O)CCC(OCc2ccccc2)CC1",
}


def score():
    data = json.loads((HERE / "first.json").read_text())
    if data.keys() != EXPECTED.keys():
        raise ValueError("Panel changed")
    for key, intermediate in EXPECTED.items():
        row = data[key]
        ranks = [i for i, cut in enumerate(row["disconnections"], 1)
                 if cut["check"] == "exact_match"
                 and Chem.CanonSmiles(cut["forward_product"]) == Chem.CanonSmiles(row["target"])
                 and Chem.CanonSmiles(intermediate) in map(Chem.CanonSmiles, cut["inputs"])]
        print(key, "routes:", row["found"], "first intermediate ranks:", ranks)


if __name__ == "__main__":
    score()
