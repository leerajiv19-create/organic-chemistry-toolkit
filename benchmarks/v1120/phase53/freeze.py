"""MIT 5.12 S05 exam 3. Run from checkout. No key dependencies."""
from pathlib import Path
from functools import lru_cache
import hashlib
import json
import re
import sys

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REQUESTS = {
    "2b": ("C[C@H]1[C@H](I)CCC1", "NaN3", "DMF"),
    "2c": ("COCCl", "H2O", ""),
    "2d": ("CCCCl", "H2O", ""),
    "2e": ("CC1(Cl)CCCCC1", "KOtBu", "t-BuOH"),
    "7a": ("C[C@H]1[C@H](I)CCCC1", "KOtBu", "t-BuOH"),
    "7b": ("CC(C)[C@H](C)[C@H](Br)CC", "NaOEt", "EtOH"),
    "10.1": ("CC1=CC=[NH+]C=C1",),
    "10.2": ("S1C=CCC=C1",),
    "10.3": ("CB1C=CC=CC=C1",),
    "10.4": ("S1C=CC=CC=C1",),
    "10.5": ("N1=CSC=C1",),
    "10.6": ("N1=CNC=C1",),
}


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


@lru_cache(None)
def identity(s):
    m = Chem.MolFromSmiles(s)
    if m:
        Chem.RemoveStereochemistry(m)
        return Chem.MolToSmiles(m)


def screen():
    ids = {identity(v[0]): k for k, v in REQUESTS.items()}
    if None in ids or len(ids) != len(REQUESTS):
        raise ValueError("Invalid or duplicate structures")
    token = re.compile(r"(?<!\w)[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]*")
    hits, files = {}, {}
    with rdBase.BlockLogs():
        for base in ("benchmarks", "tests"):
            for path in sorted((ROOT / base).rglob("*")):
                if HERE in path.parents or path.suffix not in (".csv", ".py", ".json", ".txt", ".md", ".tsv"):
                    continue
                name = path.relative_to(ROOT).as_posix()
                files[name] = digest(path)
                for n, line in enumerate(path.read_text(encoding="utf8", errors="replace").splitlines(), 1):
                    for raw in set(token.findall(line)):
                        if 4 <= len(raw) < 200:
                            item = ids.get(identity(raw.replace("\\\\", "\\")))
                            if item:
                                hits.setdefault(item, set()).add(f"{name}:{n}")
    return {"files": files, "hold": {k: sorted(v) for k, v in hits.items()}}


def predict():
    sys.path.insert(0, str(ROOT / "src"))
    import organic_chemistry_toolkit as kit

    answers = {}
    for k, (s, *conditions) in REQUESTS.items():
        if not conditions:
            result = kit.aromaticity(s, return_details=True)
            answers[k] = result["classification"]
        else:
            result = kit.predict_reaction(s, *conditions, enumerate_faces=True)
            answers[k] = dict(status=result["status"], candidates=list(result["candidates"].products),
                              favored=result["favored_groups"])
    return json.loads(json.dumps(answers))


def save(name, data):
    with (HERE / name).open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")


def verify():
    lock = json.loads((HERE / "lock.json").read_text())
    for name, expected in lock["frozen"].items():
        if digest(HERE / name) != expected:
            raise ValueError(name)
    return json.loads((HERE / "first.json").read_text())


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        source = {p.name: digest(p) for p in sorted((ROOT / "src/organic_chemistry_toolkit").glob("*.py"))}
        screening = screen()
        first = predict()
        save("screen.json", screening)
        save("first.json", first)
        save("lock.json", dict(source=source, rdkit=rdBase.rdkitVersion,
                               frozen={p: digest(HERE / p) for p in ("freeze.py", "screen.json", "first.json")}))
    else:
        first = verify()
        current = predict()
        print("Changed:", [k for k in first if first[k] != current[k]])
