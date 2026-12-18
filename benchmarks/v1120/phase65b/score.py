"""Score locked Chapter 7 predictions against manually read drawings."""
import hashlib
import json
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
LOCK = "20976959453f0c8c08b3da57fec733bc2b78062e11a341c0ab93c40a31ab5d56"
EXPECTED = {
    "7.1": "COC(=O)c1cnc(CCc2ccccc2)c(N)c1",
    "7.3": "CC(C)C1C[C@]2(C)[C@@H](C)CCC=C2C(=O)C1",
    "7.5": "O=C1CC2CCC1C2(C)CBr",
    "7.11": "O[C@@H]1CCC2=C1c1ccccc1CC2",
}


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def score(results):
    included = equal = stereo = favored = 0
    for k, answer in EXPECTED.items():
        target = Chem.CanonSmiles(answer)
        groups = results[k]["candidates"]
        exact = {Chem.CanonSmiles(s) for group in groups for s in group}
        graphs = {Chem.CanonSmiles(s, useChiral=0) for s in exact}
        graph = Chem.CanonSmiles(answer, useChiral=0)
        included += graph in graphs
        equal += graphs == {graph}
        if k in {"7.3", "7.11"}:
            stereo += target in exact
        if k == "7.11":
            favored += {Chem.CanonSmiles(s) for g in results[k]["favored"] for s in g} == {target}
        print(k, "included:", graph in graphs, "observed:", sorted(exact))
    print(f"Included {included}/4; equal {equal}/4; stereo included {stereo}/2; sole major {favored}/1")


if __name__ == "__main__":
    for name, sha in {"lock.json": LOCK, **load("lock.json")["frozen"]}.items():
        if hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != sha:
            raise ValueError(name)
    results = load("first.json")
    assert not load("screen.json")["hold"] and results.keys() == EXPECTED.keys()
    score(results)
