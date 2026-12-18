"""Portland State, Wamser 1997. Freeze question-only forward requests."""
import hashlib
import json
import sys
from pathlib import Path

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LOCAL = ROOT / "build/phase64b"
sys.path.insert(0, str(HERE.parent / "phase62b"))
import freeze as base

base.HERE = HERE
base.LIB = LOCAL / "lib"
base.WHEEL = ROOT / "build/phase63-dist" / base.WHEEL.name
base.WHASH = "c34b70130f264860ebeb7476b7d043d215b50b4b89bcb2c8175db472bf26560d"
# F prefix: CH331F97. Otherwise CH332W97. IDs identify question GIFs.
base.REQUESTS = {
    "E1_3a": ("O=C(OC1CCCCC1)c1ccccc1", "LiAlH4"),
    "E1_3c": ("O=C1CCCC1", ("primary amine", "", "CCN")),
    "E2_3a": ("CCCCC=O", "NaOH"),
    "E2_3b": ("O=C[C@H](O)[C@H](O)[C@H](O)CO", "Tollens"),
    "E2_3d": ("O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO", "HNO3"),
    "E2_4a": ("Cc1ccc(N)cc1", "HNO2/HCl"),
    "FE2_2a": ("C1=CCCC1", "Br2"),
    "FE2_2c": ("CC1=CCC1", "H2O/H+"),
    "FE3_3a": ("Cc1ccccc1C", "K2Cr2O7/H2SO4"),
    "FE3_3b": ("[O-]c1ccccc1", "CH3Br"),
    "FE3_3d": ("COc1ccc(-c2ccccc2)cc1", "Br2/FeBr3"),
    "FE3_3e": ("CCC(C)(Br)CC", "EtOH"),
}
# Require all keyed organic connectivities in a single group (order free).
# Separate exact stereo for sugars and bromination. Sole favored on F only.
STEREO = {"E2_3b", "E2_3d", "FE2_2a"}
MAJOR = {k for k in base.REQUESTS if k.startswith("F")}


def sha(name):
    return hashlib.sha256((LOCAL / name).read_bytes()).hexdigest()


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        files = ["E1.htm", "E2.htm", "Exam2.htm", "Exam3.htm"]
        files.extend(k + ".gif" for k in base.REQUESTS)
        screening = base.screen()
        base.save("screen.json", screening)
        base.save("first.json", base.predict())
        base.save("lock.json", dict(
            wheel=base.WHASH, rdkit=rdBase.rdkitVersion,
            questions={n: sha(n) for n in files},
            frozen={n: base.digest(HERE / n) for n in (
                "freeze.py", "../phase62b/freeze.py", "screen.json", "first.json")},
        ))
        print(len(screening["files"]), sorted(screening["hold"]), base.digest(HERE / "lock.json"))
    elif base.verify() != base.predict():
        raise ValueError("Replay differs")
    else:
        print("All predictions reproduced")
