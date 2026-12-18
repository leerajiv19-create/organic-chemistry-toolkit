"""Carruthers & Coldham 4e, ch. 7: all four hidden forward products."""
import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "phase62b"))
import freeze as base

base.HERE = HERE
base.LIB = ROOT / "build/books65/lib"
base.WHEEL = ROOT / "build/phase65-final-dist" / base.WHEEL.name
base.WHASH = "0a618e4097b5e5630173eb27617fdf6d27ac2627ded8ec3d8792ea8fdb2bc3c8"
BOOK = ROOT / "test problems + data/Modern Methods of Organic Synthesis.pdf"
SHA = "c95b258dee7b207105d2faabff86b05a2ffd8d0c68c9463adde19301d0a2700f"
base.REQUESTS = {
    "7.1": ("n1cc(C(=O)OC)cc(NC(=O)OCc2ccccc2)c1/C=C/c1ccccc1", ("H2/Pd", "EtOAc/AcOH")),
    "7.3": ("C=C(C)C1C[C@]2(C)[C@@H](C)CCC=C2C(=O)C1", "H2/RhCl(PPh3)3"),
    "7.5": ("O=C1C(Br)C2CCC1C2(C)CBr", ("Zn", "AcOH")),
    "7.11": ("O=C1CCC2=C1c1ccccc1CC2", "BH3.SMe2/catalytic (S)-2-methyl-CBS"),
}
# Compare principal organic product connectivity; exact stereo on 3 and 11.
# 5 is connectivity only (perspective sketch). Sole favored enantiomer on 11.
STEREO = {"7.3", "7.11"}
MAJOR = {"7.11"}


if __name__ == "__main__":
    assert hashlib.sha256(BOOK.read_bytes()).hexdigest() == SHA
    assert hashlib.sha256(base.WHEEL.read_bytes()).hexdigest() == base.WHASH
    if not base.LIB.exists():
        with ZipFile(base.WHEEL) as wheel:
            wheel.extractall(base.LIB)
    if sys.argv[1:] == ["freeze"]:
        screen = base.screen()
        base.save("screen.json", screen)
        base.save("first.json", base.predict())
        base.save("lock.json", dict(
            wheel=base.WHASH, book=SHA, rdkit=rdBase.rdkitVersion,
            frozen={n: base.digest(HERE / n) for n in (
                "freeze.py", "../phase62b/freeze.py", "screen.json", "first.json")},
        ))
        print(len(screen["files"]), screen["hold"], base.digest(HERE / "lock.json"))
    elif base.verify() != base.predict():
        raise ValueError("Replay differs")
    else:
        print("All predictions reproduced")
