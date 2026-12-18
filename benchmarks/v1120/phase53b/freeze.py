"""MIT 5.12 S05 exam 2: supplied structures, product tasks only. No key imports."""
import hashlib
import json
import re
import sys
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXAM = "280584784350d6f08534d3df7a20d2015d286edde5410f19edfc968b17adba26"
# Q5,11: full product group, ignore stereo. Q6: complete set of stereoisomers.
# Q7,11: report major-product preference separately from inclusion.
# Exclude all prior substrate hits and unmatched or ambiguous key diagrams.
REQUESTS = {
    "5a": ("C=C1CC=CCC1=C1CCCC1", "O3/DMS", ""),
    "5b": ("C#CCc1ccccc1", "HgSO4/H2SO4/H2O", ""),
    "6a": ("CC/C(C)=C/CC", "Hg(OAc)2 then NaBH4", "MeOH"),
    "6b": ("CC[C@H](C)C/C(C)=C/CC", "mCPBA", ""),
    "7b": ("C[C@H]1C(=C)CCC1", "H2/Pd-C", ""),
    "7c": ("CC(C)(C)[C@H]1CC=C(C)CC1", "BH3", "THF"),
    "11a": ("CC(C)C=C", "HBr", ""),
    "11b": ("C=C1CCCC1", "HBr/ROOR", ""),
}


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


@lru_cache(None)
def identity(s):
    mol = Chem.MolFromSmiles(s)
    if mol:
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(mol)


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
    for k, request in REQUESTS.items():
        result = kit.predict_reaction(*request, enumerate_faces=True)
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
