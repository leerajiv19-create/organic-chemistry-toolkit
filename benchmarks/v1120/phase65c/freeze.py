"""Levy chapter 4, pp. 77–79: independent product requests, not arrow scores."""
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
base.LIB = ROOT / "build/books65c/lib"
base.WHEEL = ROOT / "build/phase65-final-dist" / base.WHEEL.name
base.WHASH = "0a618e4097b5e5630173eb27617fdf6d27ac2627ded8ec3d8792ea8fdb2bc3c8"
BOOK = next((ROOT / "test problems + data").glob("arrow-pushing*.pdf"))
SHA = "11915dc0b5a90d5e62590d400e3afb79c90868d354e867d2c6af4e614cbe2d90"
# Na represents an omitted spectator for cyanide, hydroxide and methoxide.
# Omit 7j and 7o: their inputs depend on inferred A and F. Score final C/E
# only for k/l. No assumed protonation, quench or extra reagent.
base.REQUESTS = {
    "6": ("CC[C@H](C)I", "NaCN"),
    "7a": ("CI", "NaCN"),
    "7b": ("CC(Cl)C", "NaOH"),
    "7c": ("CC(Br)C", "CC(=O)[CH2-]"),
    "7d": ("CC(=O)O", "NaOMe"),
    "7e": ("CI", "[Na+].C=C(C)[O-]"),
    "7f": ("C=CC(C)(C)OC(=O)C(F)(F)F", "KF"),
    "7g": ("ClCCCC1CO1", ("RLi", "", "CCCC[Li]")),
    "7h": ("BrCc1ccccc1", ("Grignard", "", "c1ccccc1[Mg]Br")),
    "7i": ("COC(=O)CC(C)=O", "LDA"),
    "7k": ("OCCCBr", "NaOH"),
    "7l": ("OCC(CCl)CBr", "NaOH"),
    "7m": ("COc1ccc(CO)cc1", "HBr"),
    "7n": ("N#CCP(=O)(OC)OC", "KH"),
}
# Screen repeated substrates once and apply the same exclusions to both.
STEREO = {"6"}


if __name__ == "__main__":
    assert hashlib.sha256(BOOK.read_bytes()).hexdigest() == SHA
    assert hashlib.sha256(base.WHEEL.read_bytes()).hexdigest() == base.WHASH
    if not base.LIB.exists():
        with ZipFile(base.WHEEL) as wheel:
            wheel.extractall(base.LIB)
    if sys.argv[1:] == ["freeze"]:
        duplicate = base.REQUESTS.pop("7e")
        assert duplicate[0] == base.REQUESTS["7a"][0]
        screen = base.screen()
        base.REQUESTS["7e"] = duplicate
        if "7a" in screen["hold"]:
            screen["hold"]["7e"] = screen["hold"]["7a"]
        base.save("screen.json", screen)
        base.save("first.json", base.predict())
        base.save("lock.json", dict(
            wheel=base.WHASH, book=SHA, rdkit=rdBase.rdkitVersion,
            frozen={n: base.digest(HERE / n) for n in (
                "freeze.py", "../phase62b/freeze.py", "screen.json", "first.json")},
        ))
        print(len(screen["files"]), sorted(screen["hold"]), base.digest(HERE / "lock.json"))
    elif base.verify() != base.predict():
        raise ValueError("Replay differs")
    else:
        print("All predictions reproduced")
