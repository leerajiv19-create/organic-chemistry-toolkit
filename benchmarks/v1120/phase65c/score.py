"""Levy chapter 4. Compare final organic fragments, including formal charge."""
import hashlib
import json
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
LOCK = "220f588c7abfca1a67f389baab3e468de5ccc92060be17b751cea5cd54fddfa8"
EXPECTED = {
    "7f": ("FCC=C(C)C", "FC(F)(F)C(=O)[O-]"),
    "7g": ("CCCCCC1CCCO1",),
    "7l": ("ClCC1COC1",),
    "7m": ("COc1ccc(CBr)cc1",),
    "7n": ("N#C[CH-]P(=O)(OC)OC",),
}


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def organic_group(products):
    fragments = []
    for smiles in products:
        for mol in Chem.GetMolFrags(Chem.MolFromSmiles(smiles), asMols=True):
            if any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
                fragments.append(Chem.MolToSmiles(mol, isomericSmiles=False))
    return tuple(sorted(fragments))


def score(results):
    included = equal = 0
    for k, answer in EXPECTED.items():
        target = organic_group(answer)
        candidates = {organic_group(group) for group in results[k]["candidates"]}
        included += target in candidates
        equal += candidates == {target}
        print(k, "included:", target in candidates, "observed:", sorted(candidates))
    print(f"Included {included}/5; equal {equal}/5; stereo and sole major N/A")


if __name__ == "__main__":
    for name, sha in {"lock.json": LOCK, **load("lock.json")["frozen"]}.items():
        if hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != sha:
            raise ValueError(name)
    results = load("first.json")
    # Post-lock exclusion: the historical matcher skips tokens shorter than
    # four characters. Both methyl iodide prompts overlap test_choice_rows.
    prior = set(load("screen.json")["hold"]) | {"7a", "7e"}
    assert len(results) == 14 and results.keys() - prior == EXPECTED.keys()
    score(results)
