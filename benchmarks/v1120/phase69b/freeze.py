"""Carruthers & Coldham 4e, p.403. One hidden principal product, no stereo."""
import hashlib
import runpy
import sys
from pathlib import Path
from zipfile import ZipFile

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
prior = runpy.run_path(str(HERE.parent / "phase67b/freeze.py"))
base = prior["base"]
base.HERE = HERE
base.LIB = ROOT / "build/phase69b/lib"
base.WHEEL = ROOT / "build/phase68-dist" / base.WHEEL.name
base.WHASH = "c5ebeefbc1e5170a71fb48195bfe8e18f5d24a99dbb60ca379d65cd17fd60af9"
SHA = "c95b258dee7b207105d2faabff86b05a2ffd8d0c68c9463adde19301d0a2700f"
base.REQUESTS = {"6.6": ("OCCC(=C)CO", ("Ag2CO3 on celite", "benzene", None, 80))}


def screen():
    # Phase 67b includes two- and three-character SMILES.
    matcher = prior["screen"]
    matcher.__globals__["HERE"] = HERE
    return matcher()


if __name__ == "__main__":
    if hashlib.sha256(base.WHEEL.read_bytes()).hexdigest() != base.WHASH:
        raise ValueError("Wheel mismatch")
    if not base.LIB.exists():
        with ZipFile(base.WHEEL) as wheel:
            wheel.extractall(base.LIB)
    if sys.argv[1:] == ["freeze"]:
        book = ROOT / "test problems + data/Modern Methods of Organic Synthesis.pdf"
        if hashlib.sha256(book.read_bytes()).hexdigest() != SHA:
            raise ValueError("Book mismatch")
        screening = screen()
        first = base.predict()
        base.save("screen.json", screening)
        base.save("first.json", first)
        base.save("lock.json", dict(
            wheel=base.WHASH, book=SHA, rdkit=rdBase.rdkitVersion,
            frozen={n: base.digest(HERE / n) for n in (
                "freeze.py", "../phase62b/freeze.py", "../phase67b/freeze.py",
                "screen.json", "first.json")},
        ))
        print(len(screening["files"]), sorted(screening["hold"]), base.digest(HERE / "lock.json"))
    elif base.verify() != base.predict():
        raise ValueError("Replay differs")
    else:
        print("All predictions reproduced")
