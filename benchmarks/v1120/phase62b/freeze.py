"""CHEM 360 question-only manifest. Numbers are PDF page and row letters."""
import hashlib
import json
import re
import sys
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LIB = ROOT / "build/phase62b/lib"
WHEEL = ROOT / "build/phase61-dist/organic_chemistry_toolkit-1.11.0-py3-none-any.whl"
WHASH = "c6cad8027bc85dca4e09525d73004f7b364540936cb11c0a16a9361d0966debf"
PAPER = "2a49f0bc68492b97b32ec188e676ca291289d77d473335d0409fd805f2836837"

# Single profile unless separated by |. Tuple steps give reagent, solvent,
# partner. A leading * on partner swaps substrate/partner after Mg insertion.
REQUESTS = {
    "3e": ("O=C1CC(C)CCO1", "LiAlH4"),
    "10c": ("O=C1CCC(C)O1", "LiAlH4"),
    "10f": ("CC1CCCC1O", "TsCl|NEt3 heat"),
    "16a": ("COC(=O)C1CC(=O)CCC1", ("NaBH4 (excess)", "MeOH")),
    "16b": ("BrCC1CCCC1", "Mg/ether", ("Grignard", "", "*C=O")),
    "16d": ("COC(=O)C1CCCC1", ("Grignard", "", "CC[Mg]Br")),
    "16e": ("CC(C)CCO", "Jones"),
    "16g": ("C[C@H]1C[C@@H](O)CCC1", "PBr3"),
    "22b": ("CC(O)CCO", "PCC"),
    "22d": ("CCCC(=O)OC", "LiAlH4"),
    "62c": ("C#CC1CCCC1", "9-BBN/H2O2"),
    "62e": ("CCCC(OC)OC", "H2O/H+"),
    "62f": ("CCC(=O)c1ccccc1", ("Br2 excess/NaOMe", "MeOH")),
    "62g": ("COC(=O)CC", "LDA then bromoethane"),
    "63l": ("BrCCC=O", "MeOH/H+|NaOMe|H2O/H+"),
    "68c": ("C12(CCCC1)OCCO2", "H2O/H+"),
    "68g": ("COC(=O)Cc1ccccc1", ("NaOMe", "MeOH")),
    "78b": ("CC1(C)CCCCC1=O", ("Br2 excess/NaOMe", "MeOH")),
    "78c": ("CCCCC(OC)OC", "H2O/H+"),
    "78e": ("CC(=O)CC=O", "MeOH/H+"),
    "78g": ("COC(=O)C1CCCCC1=O", "ethylene glycol/H+"),
    "81b": ("O=C1CCCN1c1ccccc1", "NaOH then HCl"),
    "81g": ("OC(=O)C(C)CCC(O)C", "H+ (cat)"),
    "82i": ("O=C1CCCCO1", "MeNH2"),
    "87c": ("O=C1CC[C@H](c2ccccc2)CO1", "NaOH then HCl"),
    "87f": ("OC[C@@H](c1ccccc1)CCC(=O)O", "H+ (cat)"),
    "87g": ("CC(C)CBr", "Mg/ether|CO2/H3O+"),
    "88h": ("O=C(O)Cc1ccccc1", "SOCl2/acid", ("acyl chloride + nucleophile", "", "CCO")),
    "88i": ("COC(=O)C(C)C", "NaOH|SOCl2/acid", ("acyl chloride + nucleophile", "", "CNC")),
    "88k": ("C1=CCC(c2ccccc2)C1", "KMnO4/heat"),
    "94a": ("BrCCc1ccccc1", "Mg/ether|CO2/H3O+"),
    "94b": ("CN(C)C(=O)c1ccccc1", "NaOH|SOCl2/acid", ("acyl chloride + nucleophile", "", "OCc1ccccc1")),
    "94c": ("O=C1CCCO1", "LiAlH4"),
    "95a": ("OCC(C)(C)[C@H](C)C(=O)O", "H+ (cat)"),
    "95b": ("c1ccc2c(c1)CNC2", "EtBr excess/NaOH"),
    "101a": ("OC1CCCC1", ("PBr3 then Mg then carbonyl", "", "O=CCCc1ccccc1")),
    "101b": ("CC(C)C[C@H](O)C", "TsCl|NaOPr"),
    "101c": ("O=CCc1cccc(C(=O)CC)c1", "MeOH/H+", ("NaBH4", "MeOH"), "H2O/H+"),
    "101d": ("O=CCC1CCCCC1", ("NaOMe", "MeOH", None, 0)),
    "101g": ("COC(=O)CC(C)C", ("NaOMe", "MeOH")),
    "102j": ("CC(C)C(=O)Cl", ("acyl chloride + nucleophile", "", "N1CCCC1"), "LiAlH4"),
    "102m": ("O1CC(C)=CC2CCOC12", "H2O/H+"),
    "102n": ("OCC1CCCCC1", "Jones|SOCl2/acid", ("acyl chloride + nucleophile", "", "CCN")),
}
# Score primary organic product connectivity, plus independent exact stereo
# for stereodefined starts. Report sole favored on major questions only.
STEREO = {"16g", "87c", "87f", "95a", "101b"}
MAJOR = {"3", "10", "16", "101", "102"}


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
    if hashlib.sha256(WHEEL.read_bytes()).hexdigest() != WHASH:
        raise ValueError("Phase 61 wheel mismatch")
    with ZipFile(WHEEL) as z:
        for name in z.namelist():
            if not name.endswith("/") and z.read(name) != (LIB / name).read_bytes():
                raise ValueError(name)
    sys.path.insert(0, str(LIB))
    import organic_chemistry_toolkit as kit

    if not Path(kit.__file__).is_relative_to(LIB):
        raise ValueError("Wrong import")
    answers = {}
    for k, (start, *specs) in REQUESTS.items():
        trace = []
        candidates = favored = [(start,)]
        for step in [s for x in specs for s in (x.split("|") if isinstance(x, str) else [x])]:
            if not candidates:
                break
            prior, preferred = candidates, favored
            candidates, favored = [], []
            for group in prior:
                if len(group) != 1:
                    raise ValueError("Ambiguous intermediate")
                substrate = group[0]
                reagent, solvent, second, temperature = ([step, "", None, None] if isinstance(step, str)
                                                         else [*step, None, None][:4])
                if second and second.startswith("*"):
                    substrate, second = second[1:], substrate
                try:
                    r = kit.predict_reaction(substrate, reagent, solvent, temperature, second, enumerate_faces=True)
                except ValueError as error:
                    trace.append(dict(reagent=reagent, error=str(error)))
                    continue
                rows = list(r["candidates"].products)
                trace.append(dict(reagent=reagent, status=r["status"], candidates=rows, favored=r["favored_groups"]))
                candidates.extend(rows)
                if group in preferred:
                    favored.extend(r["favored_groups"])
        answers[k] = dict(trace=trace, candidates=candidates, favored=favored)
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
        if hashlib.sha256((LIB.parent / "q.pdf").read_bytes()).hexdigest() != PAPER:
            raise ValueError("Question hash")
        screening = screen()
        first = predict()
        save("screen.json", screening)
        save("first.json", first)
        save("lock.json", dict(wheel=WHASH, paper=PAPER, rdkit=rdBase.rdkitVersion,
                               frozen={p: digest(HERE / p) for p in ("freeze.py", "screen.json", "first.json")}))
        print(len(screening["files"]), sorted(screening["hold"]), digest(HERE / "lock.json"))
    elif verify() != predict():
        raise ValueError("Predictions changed")
    else:
        print("All predictions reproduced")
