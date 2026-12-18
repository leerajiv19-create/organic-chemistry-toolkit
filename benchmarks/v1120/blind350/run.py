"""Freeze without keys, or compare an independent run to the locked responses."""
import argparse
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import platform
import os

from rdkit import Chem, rdBase
from requests350 import rows, targets

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / "src"
sys.path.insert(0, str(SRC))
os.environ["MPLBACKEND"] = "Agg"
import organic_chemistry_toolkit as kit


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def dump(path, data):
    with path.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=1, sort_keys=True)
        f.write("\n")


@lru_cache(None)
def canon(s):
    mol = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(mol) if mol else None


def screen():
    # Compare structures as complete tokens, not substrings of larger molecules.
    checks = defaultdict(list)
    seen, hits = {}, {}
    for key, (_, op, *args) in rows.items():
        mols = args[:1]+args[2:] if op == "product" else args
        if op in ("percent", "symmetry"):
            mols = []
        structures = tuple(map(canon, mols))
        if None in structures:
            raise ValueError(key)
        label = args[1] if op == "product" else op
        signature = (label, structures or tuple(args))
        if signature in seen:
            hits[key] = seen[signature]
        seen[signature] = key
        if structures:
            checks[structures[0]].append((key, structures, op, label))
    files = {}
    tokens = re.compile(r"(?<![\w])(?:[BCFHNOPSIconbs\[0-9])[A-Za-z0-9@#()\[\]=+\\/.-]*")
    base = HERE.parents[1]
    with rdBase.BlockLogs():
        for path in sorted(base.rglob("*")):
            if HERE in path.parents or path.suffix not in (".csv",".py",".json",".md",".tsv",".txt"):
                continue
            name = path.relative_to(base).as_posix()
            files[name] = digest(path)
            for i, line in enumerate(path.read_text(encoding="utf8", errors="replace").splitlines(), 1):
                if len(line) > 20000:
                    continue
                molecules = {canon(t) for t in tokens.findall(line) if len(t)<200 and re.search("[CNOScon]",t)}
                for mol in molecules.intersection(checks):
                    for key, structures, op, label in checks[mol]:
                        if not set(structures).issubset(molecules):
                            continue
                        cues = {
                            "H":"nmr|proton", "C":"nmr|carbon", "HC":"nmr|signal", "dept":"dept",
                            "splitting":"splitting|multiplicity", "cip":"chirality|cip|configuration",
                            "isomers":"stereoisomer", "centers":"chiral|stereocent", "direction":"directing",
                            "sites":"acidic_sites", "self":"mirror|meso", "meso":"meso",
                            "route":".", "grignard":"grignard", "reduction":"reduction|NaBH4",
                        }
                        if re.search(cues.get(op,re.escape(label)), line, re.I):
                            hits.setdefault(key, f"{name}:{i}")
    print("Previous files:",len(files), "quarantined:",len(hits))
    return {"prior_files":files, "quarantine":hits}


def predict(op, s, *args):
    if op == "product":
        name = args[0]
        other = args[1] if len(args)>1 else None
        if name in kit.reaction_registry:
            r = kit.reaction_outcomes(s, name, other)
            products, favored, mode = r["outcomes"], r["major_outcomes"], "template"
        else:
            r = kit.predict_reaction(s, name, second=other, enumerate_faces=True)
            products, favored, mode = r["candidates"].products, r["favored_groups"], r["status"]
        def encode(groups):
            return sorted({".".join(sorted(g)) for g in groups})
        return dict(mode=mode, candidates=encode(products), favored=encode(favored))
    if op == "route":
        result = kit.plan_retrosynthesis(args[0], [s], required_start=s, stock_only=True,
                                         max_nodes=30, max_steps=4, top=2, show=False)
        return dict(status=result["status"], steps=[
            [step.route,list(step.inputs),step.reaction,step.product,step.check]
            for step in result["steps"].itertuples()])
    if op in ("grignard","alkene","aldol","reduction","diels","michael"):
        return [[d["forward_reaction"], sorted(d["precursors"])]
                for d in kit.retrosynthesis(s, return_details=True)
                if d["forward_status"] == "exact_match"]
    if op == "direction":
        return [list(t[1:]) for t in kit.aromatic_directing(s, return_details=True)["directors"]]
    if op == "percent":
        with redirect_stdout(io.StringIO()) as f:
            kit.acid_base(s, args[0])
        return float(re.search(r"Deprotonated: ([\d.]+)", f.getvalue())[1])
    if op == "symmetry":
        ans = kit.pericyclic_rules(s,*args)
        return ans.get("motion", ans.get("allowed"))
    if op in ("acid","base"):
        values = []
        for compound in [s,*args]:
            t = kit.compare_acidity([compound]) if op=="acid" else kit.basic_sites(compound)
            values.append(None if t.empty else float(t.midpoint.min() if op=="acid" else t.midpoint.max()))
        return values
    if op == "sites":
        return sorted(set(int(a) for a in kit.acidic_sites(s).query("midpoint < 25").atom))
    if op in ("centers","cip"):
        centers = kit.chirality(s,return_details=True)["centres"]
        return len(centers) if op=="centers" else "".join(c for _,c in centers)
    if op in ("meso","isomers","self"):
        result = kit.stereoisomers(s, include_assigned=(op!="self"),return_details=True)
        return len(result["smiles"] if op=="isomers" else result["self_mirrors"])
    if op in ("C","H","HC"):
        return [len((kit.predict_c_nmr if nucleus=="C" else kit.predict_h_nmr)(s)) for nucleus in op]
    if op == "dept":
        counts = Counter(kit.predict_c_nmr(s).attached_H)
        return [counts[1]+counts[3],counts[2]]
    if op == "splitting":
        return sorted(f"{r.H}{r.splitting}" for r in kit.predict_h_nmr(s).itertuples())
    raise KeyError(op)


def main():
    cli = argparse.ArgumentParser()
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--freeze", action="store_true")
    mode.add_argument("--rerun", type=Path)
    mode.add_argument("--screen", action="store_true")
    opt = cli.parse_args()
    if Counter(row[0] for row in rows.values()) != targets:
        raise ValueError("Check quotas")
    if opt.screen:
        print(screen()["quarantine"])
        return
    if opt.freeze:
        if any((HERE/f).exists() for f in ("first.json","lock.json","keys.json","screen.json")):
            raise FileExistsError("Baseline already initialized")
        audit = screen()
        dump(HERE/"screen.json", audit)
    else:
        audit = json.loads((HERE/"screen.json").read_text())
        for file, sha in json.loads((HERE/"lock.json").read_text()).items():
            if digest(HERE/file) != sha:
                raise ValueError(file)
    snapshot = {p.name:digest(p) for p in (SRC/"organic_chemistry_toolkit").glob("*.py")}
    answers = {}
    for key, (_, op, *args) in rows.items():
        try:
            with redirect_stdout(io.StringIO()):
                answers[key] = predict(op,*args)
        except (ValueError, TypeError, KeyError, IndexError, AttributeError) as e:
            answers[key] = {"error":f"{type(e).__name__}: {e}"}
    out = opt.rerun or HERE/"first.json"
    changed = [p.name for p in (SRC/"organic_chemistry_toolkit").glob("*.py") if snapshot.get(p.name)!=digest(p)]
    dump(out, dict(python=platform.python_version(), rdkit=rdBase.rdkitVersion,
                   source=snapshot, changed_during_run=changed, requests=rows, answers=answers))
    print(out, len(answers), "errors", sum(isinstance(v,dict) and "error" in v for v in answers.values()),
          "source changes", changed)
    if opt.freeze:
        dump(HERE/"lock.json", {f:digest(HERE/f) for f in ("requests350.py","run.py","screen.json","first.json")})


if __name__ == "__main__":
    main()
