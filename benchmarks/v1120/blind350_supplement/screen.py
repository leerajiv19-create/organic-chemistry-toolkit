"""Conservative operation and pair screen. No current predictions consulted."""
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
from rdkit import Chem, rdBase
from cases import cases

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent/"blind350"
BASE = HERE.parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def write(path, data):
    with path.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=1)
        f.write("\n")


@lru_cache(None)
def molecule(text):
    mol = Chem.MolFromSmiles(text)
    if not mol:
        return None
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def inputs(row):
    _, task, *args = row
    return frozenset(map(molecule,args[:1]+args[2:] if task=="product" else args))


def scan(keys=None):
    flags, probes, seen, files = {}, defaultdict(list), {}, {}
    earlier = json.loads((PRIOR/"first.json").read_text())["requests"]
    for key, row in cases.items():
        _, task, *args = row
        structures = inputs(row)
        if None in structures:
            raise ValueError(key)
        label = args[1] if task=="product" else task
        signature = (structures,label)
        if signature in seen:
            flags[key] = seen[signature]
        seen[signature] = key
        for old, prior in earlier.items():
            if prior[1] not in ("percent","symmetry") and structures==inputs(prior):
                flags.setdefault(key,"blind350/"+old)
        cue = {"route":".","cut":"retro|precursor|suzuki|williamson|reductive amination",
               "ez":"assign_ez|stereoisomer|geometry|[EZ]/[EZ]","basic_atom":"basic|pka",
               "alpha":"enolate|alpha hydrogens","acid":"acid|pka"}.get(task,re.escape(label))
        if keys is None:
            for s in structures:
                probes[s].append((key,structures, cue))
        elif task in ("product","cut") and keys[key]!="?":
            for group in keys[key].split("|"):
                components = frozenset(map(molecule, group.split(".")))
                if None in components:
                    raise ValueError(key)
                for s in structures:
                    if components!={s}:
                        probes[s].append((key,components|{s},"."))
    with rdBase.BlockLogs():
        for path in sorted(BASE.rglob("*")):
            if HERE in path.parents or path.suffix not in (".csv",".py",".json",".txt",".md",".tsv"):
                continue
            name = path.relative_to(BASE).as_posix()
            files[name] = sha(path)
            for i, line in enumerate(path.read_text(encoding="utf8", errors="replace").splitlines(),1):
                if len(line)>20000:
                    continue
                tokens = re.findall(r"(?<![\w])[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]*",line)
                mols = {molecule(t) for t in tokens if 1<len(t)<200}
                for s in mols.intersection(probes):
                    for key,required,cue in probes[s]:
                        if required<=mols and re.search(cue,line,re.I):
                            flags.setdefault(key, f"{name}:{i}")
    return dict(files=files,flags=flags)


if __name__=="__main__":
    print(scan()["flags"])
