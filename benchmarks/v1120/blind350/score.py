"""Independent read-only score of first or later predictions. No toolkit import."""
from collections import Counter
from pathlib import Path
import argparse
import csv
import hashlib
import json
import string

from rdkit import Chem

HERE = Path(__file__).resolve().parent
MAJOR = {"11-27a":"CC=C(C)C", "11-52":"CC(C)=C(C)CC", "11-58b":"CCC(C)=C(C)C",
         "11-58c":"CC1(OC)C(C)CCC1", "14-30":"CC(Cl)C=Cc1ccccc1",
         "23-58b":"CCOC(=O)C(c1ccccc1)C(=O)c1ccccc1",
         "23-58d":"CCOC(=O)C=Cc1ccccc1"}
RETRO = {"grignard","aldol","alkene","diels","reduction","michael"}


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def expected(rows):
    keys = {k:"target" for k,v in rows.items() if v[1]=="route"}
    for line in (HERE/"key.txt").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        prefix, *values = line.split()
        for letter, value in zip(string.ascii_lowercase, values):
            key = prefix + (letter if len(values)>1 else "")
            if key in keys:
                raise ValueError(key)
            keys[key] = value
    if keys.keys()!=rows.keys():
        raise ValueError(keys.keys() ^ rows.keys())
    return keys


def canonical(text, stereo=True):
    mol = Chem.MolFromSmiles(text)
    if not mol:
        raise ValueError(text)
    if not stereo:
        Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def route_found(value, start, target):
    # Each step was replayed by the planner. Also verify ordered stock closure.
    stocks = {}
    for number, inputs, _, product, check in value.get("steps", []):
        available = stocks.setdefault(number, {canonical(start)})
        if not available or not inputs or check!="exact_match" or not set(map(canonical,inputs))<=available:
            available.clear()
            continue
        available.add(canonical(product))
    return any(canonical(target) in s for s in stocks.values())


def evaluate(k, row, key, value):
    _, op, *args = row
    if key == "?":
        return {}
    if op == "route":
        return {"route":route_found(value,*args)}
    if op == "product":
        candidates = value.get("candidates",[])
        if key == "-":
            return {"negative_emission":bool(candidates)}
        exact = {canonical(x) for x in key.split("|")}
        needed = {canonical(x,False) for x in exact}
        actual = {canonical(x,False) for x in candidates}
        # Each expected co-product group must occur in one prediction; extra
        # byproducts are tolerated only by inclusion, never by equality.
        included = all(any(not (Counter(x.split("."))-Counter(y.split("."))) for y in actual)
                       for x in needed)
        result = {"included":included, "same_set":needed==actual}
        if any("@" in x or "/" in x for x in exact):
            full = set(map(canonical,candidates))
            result.update(stereo_included=exact<=full, stereo_set=exact==full)
        if k in MAJOR:
            result["favored"] = {canonical(MAJOR[k],False)}=={
                canonical(x,False) for x in value.get("favored",[])}
        return result
    if op in RETRO:
        wanted = set(map(canonical,key.split("|")))
        got = {canonical(".".join(inputs)) for name,inputs in value} if isinstance(value,list) else set()
        return {"precursor":bool(wanted & got)}
    if isinstance(value,dict):
        match = False
    elif op in ("acid","base"):
        # Indices are ordered from weak to strong.
        series = [value[int(i)-1] for i in key]
        match = None not in series and all((a>b if op=="acid" else a<b)
                                           for a,b in zip(series,series[1:]))
    elif op == "direction":
        match = value == [["meta" if key[0]=="m" else "ortho/para",
                           "activating" if key[-1]=="+" else "deactivating"]]
    elif op == "percent":
        match = abs(value-float(key))<=0.5
    elif op == "splitting":
        match = value == sorted(key.split(","))
    elif op in ("C","H","HC","dept","sites"):
        match = value == list(map(int,key.split(",")))
    elif key in ("yes","no"):
        match = value is (key=="yes")
    else:
        match = str(value)==key
    return {"direct":match}


def scores(snapshot, rows, keys, flags):
    if snapshot["requests"]!=rows or snapshot["answers"].keys()!=rows.keys():
        raise ValueError("Different request set")
    output = {}
    for k,row in rows.items():
        answer = snapshot["answers"][k]
        result = evaluate(k,row,keys[k],answer)
        error = answer.get("error","") if isinstance(answer,dict) else ""
        output[k] = dict(case=k, area=row[0], task=row[1],
                         quarantine=flags.get(k,""), unresolved=keys[k]=="?",
                         error=error, **result)
    return output


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("snapshot", nargs="?", type=Path)
    cli.add_argument("--save", type=Path)
    args = cli.parse_args()
    for file, sha in load(HERE/"lock.json").items():
        if hashlib.sha256((HERE/file).read_bytes().replace(b"\r\n",b"\n")).hexdigest()!=sha:
            raise ValueError(file)
    baseline = load(HERE/"first.json")
    rows = baseline["requests"]
    keys = expected(rows)
    flags = load(HERE/"screen.json")["quarantine"]
    flags.update(load(HERE/"additional_flags.json"))
    first = scores(baseline,rows,keys,flags)
    data = scores(load(args.snapshot),rows,keys,flags) if args.snapshot else first
    metrics = ("direct","included","same_set","favored","stereo_included","stereo_set",
               "precursor","route","negative_emission")
    if args.save:
        with args.save.open("x",encoding="utf8",newline="") as f:
            writer = csv.DictWriter(f,["case","area","task","quarantine","unresolved","error",*metrics])
            writer.writeheader()
            writer.writerows(data.values())
    eligible = [k for k in rows if k not in flags and keys[k]!="?"]
    print("Raw",len(rows),"quarantine",len(flags),"other unresolved",len(rows)-len(eligible)-len(flags),
          "eligible",len(eligible),"eligible errors",sum(bool(data[k]["error"]) for k in eligible))
    for area in [*sorted({v[0] for v in rows.values()}),"ALL"]:
        items = [data[k] for k in eligible if area in (rows[k][0],"ALL")]
        print(area,len(items),*(f"{m}={sum(x.get(m,False) for x in items)}/{sum(m in x for x in items)}"
              for m in metrics if any(m in x for x in items)))
    print("Numbered problems",len({k.split(".")[0].rstrip(string.ascii_lowercase) for k in eligible}))
    products = [k for k in eligible if "included" in data[k]]
    for label, template in [("guided",True),("profile or unsupported",False)]:
        group = [k for k in products if (baseline["answers"][k].get("mode")=="template")==template]
        print(label, len(group), *(f"{m}={sum(data[k][m] for k in group)}" for m in ("included","same_set")))
    if args.snapshot:
        for m in metrics:
            changes = [k for k in eligible if data[k].get(m)!=first[k].get(m)]
            if changes:
                print(m, *[("+" if data[k][m] else "-")+k for k in changes])


if __name__ == "__main__":
    main()
