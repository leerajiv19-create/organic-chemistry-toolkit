"""Warren & Wyatt 2e, chapter 28. Worked development targets only."""
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WHEEL = ROOT / "build/phase70-dist/organic_chemistry_toolkit-1.11.0-py3-none-any.whl"
WHASH = "0f83ec38367198f62625a90715c1bceecd10d97ccc24684c211c9fc9770e0fca"
BOOK = "cb8d478b39d25d7ba2ea020fad9d1373cab2674aad8a67b078240d760b12be46"
TARGETS = {
    "1": ("CC1=CC(=O)CCC1(CC(=O)OCC)C(=O)OCC", "C14H20O5"),
    "14": ("COc1ccc(OC)c(C2(CC(=O)OC)CCC(=O)O2)c1", "C15H18O6"),
    "24": ("O=C1C[C@H]2COC(C)(C)OC[C@H]2C1", "C10H16O3"),
    "34": ("O=C1C=CC2(CCC(OCc3ccccc3)CC2)C1", "C17H20O2"),
}
# Shared small carbonyl, alcohol and aromatic inventory, not book-supplied.
STOCK = """CO CCO OCCO C=O CC=O CCC=O CC(C)=O CCC(C)=O O=C1CCCC1
O=C1CCCCC1 C=CC(C)=O C=CC=O COC(C)=O CCOC(C)=O CCOC(=O)CC(C)=O
CCOC(=O)CC(=O)OCC CCOC(=O)C=C BrCC(=O)OCC CBr CCBr BrCc1ccccc1
Oc1ccc(O)cc1 COc1ccc(OC)cc1 O=Cc1ccccc1""".split()
OPTIONS = dict(max_steps=4, max_nodes=50, top=5, carbon_stock=True, stock_only=True,
               strict_stereo=True, forward_depth=0, search="astar", show=False)


def screen():
    spec = importlib.util.spec_from_file_location("phase67b", HERE.parent / "phase67b/freeze.py")
    previous = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    previous.HERE = HERE
    previous.base.REQUESTS = TARGETS
    return previous.screen()


def predict():
    sys.path.insert(0, str(WHEEL))
    import organic_chemistry_toolkit as toolkit
    if not toolkit.__file__.startswith(str(WHEEL)):
        raise RuntimeError("Wrong import")
    rows = {}
    for key, (target, formula) in TARGETS.items():
        if CalcMolFormula(Chem.MolFromSmiles(target)) != formula:
            raise ValueError(key)
        result = toolkit.plan_retrosynthesis(target, STOCK, **OPTIONS)
        row = {k: result[k] for k in ("target", "found", "limited", "expanded", "status")}
        for field in ("steps", "disconnections"):
            row[field] = json.loads(result[field].to_json(orient="records"))
        rows[key] = row
        print(key, row["found"], row["limited"], len(row["disconnections"]))
    return rows


def digest(path):
    return hashlib.sha256((HERE / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def save(name, value):
    with (HERE / name).open("x", encoding="utf8", newline="\n") as f:
        json.dump(value, f, indent=2, sort_keys=True)
        f.write("\n")


def main():
    if hashlib.sha256(WHEEL.read_bytes()).hexdigest() != WHASH:
        raise ValueError("Wheel mismatch")
    if sys.argv[1:] == ["freeze"]:
        book = ROOT / "test problems + data/organic synthesis the disconnection approach.pdf"
        if hashlib.sha256(book.read_bytes()).hexdigest() != BOOK:
            raise ValueError("Book mismatch")
        report = screen()
        print(len(report["files"]), report["hold"])
        results = predict()
        save("screen.json", report)
        save("first.json", results)
        files = ["replay.py", "../phase67b/freeze.py", "../phase62b/freeze.py",
                 "screen.json", "first.json"]
        save("lock.json", dict(wheel=WHASH, book=BOOK, rdkit=rdBase.rdkitVersion,
                               frozen={n: digest(n) for n in files}))
        print(digest("lock.json"))
    else:
        lock = json.loads((HERE / "lock.json").read_text())
        for name, expected in lock["frozen"].items():
            if digest(name) != expected:
                raise ValueError(name)
        if predict() != json.loads((HERE / "first.json").read_text()):
            raise ValueError("Predictions changed")
        print("Reproduced")


if __name__ == "__main__":
    main()
