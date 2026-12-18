"""Score frozen endpoint predictions against Levy ch. 6, printed 236–241."""
import hashlib
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

HERE = Path(__file__).resolve().parent
LOCK = "e8d426654ff181a3b1f2aea980b07a97a98d6c89444bda29937c4ae1f903bbc5"
# Each entry lists alternative products, not fragments formed together.
EXPECTED = {
    "3d": ("CC(C)(C)/C=C/CC(C)=C", "CC(C)(C)/C=C/C=C(C)C",
           "CC(C)=C(C)/C=C/C(C)C", "C=C(C)C(C)/C=C/C(C)C"),
    "4a": ("CC(C)(C)C(C)(OC(C)=O)/C=C/C(C)(C)C", "CC(C)(C)C(=C)/C=C/C(C)(C)C"),
    "4b": ("CC(N)/C=C/CC(C)=O", "C/C=C/C(N)CC(C)=O", "C/C=C\\C(N)CC(C)=O",
           "C/C=C/C=C/C(C)=O", "C/C=C\\C=C\\C(C)=O", "C/C=C/C=C\\C(C)=O", "C/C=C\\C=C/C(C)=O"),
    "4d": ("C=C/C=C\\C=C", "C=C/C=C/C=C", "C=CCC/C=C/Br", "C1=CC=CCC1"),
    "5": ("C/C=C(C)/C(C)=O",),
    "6a": ("C/C=C(C)\\C(C)=O",),
    "6b": ("CC/C=C(C)/C(C)=O",),
    "6c": ("CC/C=C(C)\\C(C)=O",),
    "6d": ("CC/C=C(C)/C(C)=O",),
}
GEOMETRY = {"5": "E", "6a": "Z", "6b": "E", "6c": "Z", "6d": "E"}


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def verify():
    for name, sha in {"lock.json": LOCK, **load("lock.json")["frozen"]}.items():
        if hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != sha:
            raise ValueError(name)
    results = load("first.json")
    prior = set(load("screen.json")["hold"])
    assert prior == {"3a", "3b", "3c", "4c"} and results.keys() == prior | EXPECTED.keys()
    formulas = {
        "3d": ["C10H18"] * 4, "4a": ["C14H26O2", "C12H22"],
        "4b": ["C7H13NO"] * 3 + ["C7H10O"] * 4,
        "4d": ["C6H8", "C6H8", "C6H9Br", "C6H8"],
    }
    for k, products in EXPECTED.items():
        mols = [Chem.MolFromSmiles(s) for s in products]
        assert all(Chem.GetFormalCharge(m) == 0 for m in mols)
        if k in GEOMETRY:
            formulas[k] = ["C6H10O" if k in ("5", "6a") else "C7H12O"]
            assert [str(b.GetStereo()) for b in mols[0].GetBonds() if b.GetStereo()] == [
                "STEREO" + GEOMETRY[k]]
        assert [CalcMolFormula(m) for m in mols] == formulas[k], k
        assert len({Chem.MolToSmiles(m) for m in mols}) == len(products)
    return results


def identities(groups, stereo):
    return {Chem.MolToSmiles(fragment, isomericSmiles=stereo)
            for group in groups for s in group
            for fragment in Chem.GetMolFrags(Chem.MolFromSmiles(s), asMols=True)
            if any(a.GetAtomicNum() == 6 for a in fragment.GetAtoms())}


def score(results):
    for stereo, keys in ((False, EXPECTED), (True, GEOMETRY)):
        any_hit = included = equal = hits = total = 0
        for k in keys:
            target = identities([EXPECTED[k]], stereo)
            observed = identities(results[k]["candidates"], stereo)
            count = len(target & observed)
            hits += count
            total += len(target)
            any_hit += bool(count)
            included += target <= observed
            equal += target == observed
            print(k, f"{count}/{len(target)}", "observed:", sorted(observed))
        print("Exact stereo" if stereo else "Connectivity", f"endpoints {hits}/{total};",
              f"any {any_hit}/{len(keys)}; included {included}/{len(keys)}; equal {equal}/{len(keys)}")


if __name__ == "__main__":
    score(verify())
