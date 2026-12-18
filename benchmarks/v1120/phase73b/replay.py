"""Bruice 8e, printed 849. First route only; 69b asks for two."""
import hashlib
import json
import sys
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WHEEL = ROOT / "build/phase72-final-dist/organic_chemistry_toolkit-1.11.0-py3-none-any.whl"
WHASH = "8a682067dfbd3c976bce252fbb790d988b353b7fbd6b34c15b5f483ead43eb86"
BOOK = "a66020036c0b3ee9b0d33ea118c58a06a409aaeed5bacea9abf0ba0d65d8de24"

# Book start, book target (unspecified stereochemistry), formula check.
CASES = {
    "66b": ("CC(=O)CCCC(=O)OC", "CC1(C)C(=O)CCCC1=O", "C8H12O2"),
    "66d": ("CCOC(=O)CCCCC(=O)OCC", "CCCC1CCCC1=O", "C8H14O"),
    "69a": ("O=C1CCCCC1", "CCCCC1CCCCC1=O", "C10H18O"),
    "69b": ("O=C1CCCCC1", "CCCC(=O)C1CCCCC1=O", "C10H16O2"),
    "69d": ("O=C1CCCCC1", "O=CC1CCCCC1=O", "C7H10O2"),
    "69e": ("O=C1CCCCC1", "CC1CC(=O)CC2CCCC(=O)C12", "C11H16O2"),
}
# Analyst-supplied common carbon donors. Check actual use of book start separately.
EXTRA = "CI CCBr CCCBr CCCCBr CCOC=O CCOC(C)=O CCOC(=O)CCC CCCC(=O)Cl C=CC(C)=O CC=CC(C)=O".split()
OPTIONS = dict(max_steps=4, max_nodes=50, top=5, carbon_stock=True, stock_only=True,
               strict_stereo=True, forward_depth=0, search="astar", show=False)


def digest(path):
    return hashlib.sha256((HERE / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def save(name, value):
    with (HERE / name).open("x", encoding="utf8", newline="\n") as f:
        json.dump(value, f, indent=2, sort_keys=True)
        f.write("\n")


def screen():
    sys.path.insert(0, str(HERE.parent / "phase71b"))
    import replay as prior
    prior.HERE = HERE
    prior.TARGETS = {k: v[1:] for k, v in CASES.items()}
    return prior.screen()


def predict():
    sys.path.insert(0, str(WHEEL))
    import organic_chemistry_toolkit as toolkit
    if not toolkit.__file__.startswith(str(WHEEL)):
        raise RuntimeError("Wrong import")
    rows = {}
    for key, (start, target, formula) in CASES.items():
        if CalcMolFormula(Chem.MolFromSmiles(target)) != formula:
            raise ValueError(key)
        result = toolkit.plan_retrosynthesis(target, [start, *EXTRA], **OPTIONS)
        row = {k: result[k] for k in ("target", "found", "limited", "expanded", "status")}
        for field in ("steps", "disconnections"):
            row[field] = json.loads(result[field].to_json(orient="records"))
        rows[key] = row
        print(key, row["found"], row["limited"], len(row["disconnections"]))
    return rows


if __name__ == "__main__":
    if hashlib.sha256(WHEEL.read_bytes()).hexdigest() != WHASH:
        raise ValueError("Wheel mismatch")
    if sys.argv[1:] == ["freeze"]:
        book = ROOT / "test problems + data/CHMB41 + 42 text.pdf"
        if hashlib.sha256(book.read_bytes()).hexdigest() != BOOK:
            raise ValueError("Book mismatch")
        report = screen()
        if report["hold"]:
            raise ValueError(report["hold"])
        save("screen.json", report)
        save("first.json", predict())
        files = ["replay.py", "../phase71b/replay.py", "../phase67b/freeze.py",
                 "../phase62b/freeze.py", "screen.json", "first.json"]
        save("lock.json", dict(wheel=WHASH, book=BOOK, rdkit=rdBase.rdkitVersion,
                               frozen={n: digest(n) for n in files}))
        print(len(report["files"]), digest("lock.json"))
    else:
        lock = json.loads((HERE / "lock.json").read_text())
        for name, expected in lock["frozen"].items():
            if digest(name) != expected:
                raise ValueError(name)
        if predict() != json.loads((HERE / "first.json").read_text()):
            raise ValueError("Replay differs")
