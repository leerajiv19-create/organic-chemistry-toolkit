"""Levy chapter 6, printed 110–112. Question-only manifest."""
import hashlib
import re
import sys
from pathlib import Path
from zipfile import ZipFile

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "phase62b"))
import freeze as base

base.HERE = HERE
base.LIB = ROOT / "build/phase67b/lib"
base.WHEEL = ROOT / "build/phase66-dist" / base.WHEEL.name
base.WHASH = "70d2a7e60c6cb441c6d41e40720d2937f3486341cb6eb2faa09b2ad2cd4d6cde"
SHA = "11915dc0b5a90d5e62590d400e3afb79c90868d354e867d2c6af4e614cbe2d90"
# Use the specified base from 5 for the generic base in 6.
base.REQUESTS = {
    "3a": ("CC(Br)CC", ("AgCN", "DMSO")),
    "3b": ("CC/C=C/CO", "CH3COOH|NaOH"),
    "3c": ("CC(C)(C)CO", ("HBr", "CH3COOH")),
    "3d": ("CC(C)(C)/C=C/C(O)C(C)C", ("HBr", "CH3COOH")),
    "4a": ("CC(C)(C)[C@](C)(OS(=O)(=O)c1ccc(C)cc1)/C=C/C(C)(C)C", "CH3COOH"),
    "4b": ("CC(I)/C=C/CC(C)=O", "NaNH2"),
    "4c": ("O=C1C(Br)CCCC1", "NaOH"),
    "4d": ("C=CCC(Br)C=C", "AgNO3"),
    "5": ("C[C@@H](Br)[C@H](C)C(C)=O", "NaNH2"),
    "6a": ("C[C@H](Br)[C@H](C)C(C)=O", "NaNH2"),
    "6b": ("CC[C@@H](Br)[C@H](C)C(C)=O", "NaNH2"),
    "6c": ("CC[C@@H](Br)[C@@H](C)C(C)=O", "NaNH2"),
    "6d": ("CC[C@H](Br)[C@@H](C)C(C)=O", "NaNH2"),
}
STEREO = {"5", "6a", "6b", "6c", "6d"}


def screen():
    ids = {}
    for k, (start, _) in base.REQUESTS.items():
        identity = base.identity(start)
        if not identity:
            raise ValueError(start)
        ids.setdefault(identity, []).append(k)
    token = re.compile(r"(?<!\w)[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]{1,198}(?!\w)")
    hits, files = {}, {}
    with rdBase.BlockLogs():
        for folder in ("benchmarks", "tests"):
            for path in sorted((ROOT / folder).rglob("*")):
                if HERE in path.parents or path.suffix not in (".csv", ".py", ".json", ".txt", ".md", ".tsv"):
                    continue
                name = path.relative_to(ROOT).as_posix()
                files[name] = base.digest(path)
                for n, line in enumerate(path.read_text(encoding="utf8", errors="replace").splitlines(), 1):
                    for raw in set(token.findall(line)):
                        for k in ids.get(base.identity(raw.replace("\\\\", "\\")), ()):
                            hits.setdefault(k, set()).add(f"{name}:{n}")
    return {"files": files, "hold": {k: sorted(v) for k, v in hits.items()}}


if __name__ == "__main__":
    if hashlib.sha256(base.WHEEL.read_bytes()).hexdigest() != base.WHASH:
        raise ValueError("Wheel mismatch")
    if not base.LIB.exists():
        with ZipFile(base.WHEEL) as wheel:
            wheel.extractall(base.LIB)
    if sys.argv[1:] == ["freeze"]:
        book = next((ROOT / "test problems + data").glob("arrow-pushing*.pdf"))
        if hashlib.sha256(book.read_bytes()).hexdigest() != SHA:
            raise ValueError("Book mismatch")
        screening = screen()
        first = base.predict()
        base.save("screen.json", screening)
        base.save("first.json", first)
        base.save("lock.json", dict(
            wheel=base.WHASH, book=SHA, rdkit=rdBase.rdkitVersion,
            frozen={n: base.digest(HERE / n) for n in (
                "freeze.py", "../phase62b/freeze.py", "screen.json", "first.json")},
        ))
        print(len(screening["files"]), sorted(screening["hold"]), base.digest(HERE / "lock.json"))
    elif base.verify() != base.predict():
        raise ValueError("Replay differs")
    else:
        print("All predictions reproduced")
