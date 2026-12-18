"""Phase 44. Build requests without any answer file or reference implementation."""
import argparse
import hashlib
import json
import os
import platform
import re
import sys
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, DataStructs, RDConfig, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NCI = Path(RDConfig.RDDataDir) / "NCI/first_5K.smi"


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def save(name, obj):
    with (HERE / name).open("x", encoding="utf8", newline="\n") as out:
        json.dump(obj, out, sort_keys=True, separators=(",", ":"))
        out.write("\n")


def verify():
    for name, expected in json.loads((HERE / "lock.json").read_text()).items():
        if sha(HERE / name) != expected:
            raise ValueError(f"Lock mismatch in {name}")


def book():
    rows = {f"P5.2.{code}": ("C", Chem.MolToSmiles(Chem.MolFromSequence(code)))
            for code in "ACDEFGHIKLMNPQRSTVWY"}
    for part, s in zip("abcd", ["Cc1ccccc1", "CC(=O)CCC", "Cc1ccc(C)cc1",
                                "Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl"]):
        rows["5.16." + part] = ("C", s)
    for part, s in zip("1237", ["CCCCl", "CC(C)CCl", "CCC(Cl)CC", "C=Cc1ccccc1"]):
        rows["5.3.1." + part] = ("H", s)
    return rows


@lru_cache(None)
def identity(s):
    m = Chem.MolFromSmiles(s)
    if m:
        Chem.RemoveStereochemistry(m)
        return Chem.MolToSmiles(m)


def screen(rows):
    files, prior, matches = {}, {}, {}
    ids = {identity(s): k for k, (_, s) in rows.items()}
    if None in ids or len(ids) != len(rows):
        raise ValueError("Malformed or duplicate book structure")
    token = re.compile(r"(?<!\w)[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]*")
    cue = re.compile(r"nmr|signal|spectr|dept|splitting|multiplicity|['\"](?:H|C|HC)['\"]", re.I)
    with rdBase.BlockLogs():
        for base in ("benchmarks", "tests"):
            for path in sorted((ROOT / base).rglob("*")):
                if HERE in path.parents or path.suffix not in (".csv", ".py", ".json", ".txt", ".md", ".tsv"):
                    continue
                file = path.relative_to(ROOT).as_posix()
                files[file] = sha(path)
                lines = path.read_text(encoding="utf8", errors="replace").splitlines()
                for i, line in enumerate(lines):
                    for raw in set(token.findall(line)):
                        if not 4 <= len(raw) < 200:
                            continue
                        mol = identity(raw.replace("\\\\", "\\"))
                        if mol:
                            prior.setdefault(mol, f"{file}:{i+1}")
                        if mol in ids and cue.search(" ".join(lines[max(0, i-3):i+4])):
                            matches.setdefault(ids[mol], []).append(f"{file}:{i+1}")
    return dict(files=files, holds=matches), prior


def sample(rows, prior):
    fingerprints, shapes, skipped = [], set(), {}
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    excluded = {identity(s) for _, s in rows.values()}
    lines = NCI.read_text().splitlines()
    with rdBase.BlockLogs():
        for line in sorted(lines, key=lambda x: hashlib.sha256(x.strip().encode()).digest()):
            s, number = line.split()
            m = Chem.MolFromSmiles(s)
            if not m or "." in s or not 7 <= m.GetNumAtoms() <= 35 or Chem.FindPotentialStereo(m):
                continue
            if any(a.GetAtomicNum() not in (6, 7, 8, 9, 16, 17, 35, 53) or a.GetFormalCharge()
                   or a.GetNumRadicalElectrons() or (a.IsInRing() and not a.GetIsAromatic())
                   for a in m.GetAtoms()):
                continue
            if all(a.GetDegree() <= 2 for a in m.GetAtoms()) or identity(s) in excluded:
                continue
            if identity(s) in prior:
                skipped[number] = prior[identity(s)]
                continue
            shape = Chem.MolToSmiles(MakeScaffoldGeneric(m))
            fingerprint = fp.GetFingerprint(m)
            if shape in shapes or max(DataStructs.BulkTanimotoSimilarity(fingerprint, fingerprints), default=0) >= .60:
                continue
            shapes.add(shape)
            fingerprints.append(fingerprint)
            rows["NCI." + number] = ("partition", Chem.MolToSmiles(m))
            if len(shapes) == 650:
                return skipped
    raise ValueError("Insufficient diverse structures")


def source():
    return {p.name: sha(p) for p in (ROOT / "src/organic_chemistry_toolkit").glob("*.py")}


def run(rows):
    hashes = source()
    sys.path.insert(0, str(ROOT / "src"))
    os.environ["MPLBACKEND"] = "Agg"
    import organic_chemistry_toolkit as kit
    answers = {}
    for key, (op, s) in rows.items():
        try:
            frame = kit.predict_h_nmr(s) if op == "H" else kit.predict_c_nmr(s)
            answers[key] = (sorted([sorted(map(int, r.atoms)), int(r.C), int(r.attached_H)]
                                   for r in frame.itertuples()) if op == "partition" else len(frame))
        except (ValueError, TypeError, IndexError, AttributeError, KeyError) as exc:
            answers[key] = {"error": str(exc)}
    if hashes != source():
        raise RuntimeError("Package changed during run")
    return dict(source=hashes, rdkit=rdBase.rdkitVersion, python=platform.python_version(),
                requests=rows, answers=answers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "compare"])
    if parser.parse_args().action == "freeze":
        if any((HERE / f).exists() for f in ("lock.json", "first.json", "screen.json", "score.py")):
            raise FileExistsError("Already initialized")
        rows = book()
        audit, prior = screen(rows)
        audit["nci_sha256"] = sha(NCI)
        audit["nci_prior"] = sample(rows, prior)
        save("screen.json", audit)
        save("first.json", run(rows))
        save("lock.json", {n: sha(HERE / n) for n in ("freeze.py", "first.json", "screen.json")})
        print(len(rows), "locked;", len(audit["holds"]), "book overlap holds")
    else:
        verify()
        first = json.loads((HERE / "first.json").read_text())
        current = run(first["requests"])
        print("Changed:", [k for k, v in current["answers"].items() if first["answers"][k] != v])
