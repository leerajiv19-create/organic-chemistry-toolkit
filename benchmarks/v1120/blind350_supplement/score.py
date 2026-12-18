"""Read-only scoring. --audit repeats the cross-panel search."""
import argparse
from collections import Counter
import csv
import importlib.util
import json
from pathlib import Path
import re
from rdkit import rdBase
from cases import cases, needed
from extra import extra
from screen import BASE, HERE, PRIOR, inputs, molecule, scan, sha

spec = importlib.util.spec_from_file_location("original_score", PRIOR/"score.py")
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
load = old.load
keys = load(HERE/"key.json") | load(HERE/"extra_key.json")
major = {"M7.57a","M7.57b","M7.58b","W24.31"}


def audit():
    # Look for pairs across lines too, including reverse-direction matches.
    # Whole-file hits are leads, not necessarily the same exercise.
    report = scan(keys)
    print("Line flags", report["flags"])
    print("File drift", set(report["files"].items()) ^ set(load(HERE/"screen.json")["files"].items()))
    probes = {}
    for k, row in cases.items():
        if keys[k]=="?":
            continue
        groups = [inputs(row)]
        if row[1] in ("product","cut"):
            groups = [{s,molecule(t)} for s in inputs(row)
                      for group in keys[k].split("|") for t in group.split(".")]
        probes[k] = groups
    hits = {}
    def check(name, structures):
        for k, groups in probes.items():
            if any(g <= structures for g in groups):
                hits.setdefault(k,[]).append(name)
    with rdBase.BlockLogs():
        prior = load(PRIOR/"first.json")
        expected = old.expected(prior["requests"])
        for n,row in prior["requests"].items():
            tokens = row[2:] + re.split(r"[.|]",expected[n])
            check(n, {molecule(x) for x in tokens if isinstance(x,str)})
        for name in report["files"]:
            path = BASE/name
            if PRIOR in path.parents:
                continue
            text = path.read_text(encoding="utf8",errors="replace")
            if path.suffix==".json":
                text = json.dumps(json.loads(text),ensure_ascii=False).replace("\\\\","\\")
            tokens = re.findall(r"(?<![\w])[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]*",text)
            check(name,{molecule(t) for t in tokens if len(t)<200})
    for k,names in hits.items():
        print(k,len(names),names[:12])


def evaluate(k,row,v):
    _, op,*args = row
    key = keys[k]
    if key=="?":
        return {}
    if op in ("basic_atom","ez","alpha"):
        return {"direct":v==key}
    if op=="cut":
        return old.evaluate(k,["","reduction",*args],key,v)
    result = old.evaluate(k,row,key,v)
    if k in major:
        result["favored"] = {molecule(x) for x in v.get("favored",[])}=={molecule(key)}
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("comparison",type=Path,nargs="?")
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--save",type=Path)
    opts = parser.parse_args()
    for filename,digest in (load(HERE/"lock.json") | load(HERE/"extra_lock.json")).items():
        if sha(HERE/filename)!=digest:
            raise ValueError(filename)
    first = load(HERE/"first.json")
    data = load(opts.comparison) if opts.comparison else first
    second = load(HERE/"extra.json")
    if second["requests"]!=extra or second["answers"].keys()!=extra.keys():
        raise ValueError("extra request mismatch")
    if data["requests"]!=cases or data["answers"].keys()!=cases.keys() or keys.keys()!=cases.keys() | extra.keys():
        raise ValueError("request/key mismatch")
    print("Changed answers:",[k for k in cases if first["answers"][k]!=data["answers"][k]])
    print("Changed source files:",len(set(first["source"].items())-set(data["source"].items())))
    cases.update(extra)
    answers = data["answers"] | second["answers"]
    if opts.audit:
        audit()
    rows, counts = [], Counter()
    flags = {**load(HERE/"screen.json")["flags"],**load(HERE/"extra_screen.json")["flags"],
             "M7.57c":"v1110/f16_key.csv:14","M18.24a":"chmb41/run.py:66",
             "W25.7.2A":"v1110/photo_drawings.py:35-36",
             "M7.53a":"textbooks/chapters13_18.py","M18.27a":"v1110/f14_key.csv"}
    for k,row in cases.items():
        area,task = row[:2]
        state = flags.get(k) or ("unresolved" if keys[k]=="?" else
                                 "reserve" if counts[area]>=needed[area] else "selected")
        metrics = evaluate(k,row,answers[k])
        if state=="selected":
            if not metrics:
                raise ValueError(k)
            counts[area]+=1
        rows.append(dict(case=k,area=area,task=task,state=state,**metrics))
    print(counts, sum(counts.values()),"remaining",Counter(needed)-counts)
    for metric in ("direct","included","same_set","stereo_included","stereo_set","favored","precursor","route"):
        values = [r[metric] for r in rows if metric in r and r["state"]=="selected"]
        print(metric,sum(values),len(values))
    if opts.save:
        with opts.save.open("x",newline="",encoding="utf8") as f:
            w = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            w.writeheader()
            w.writerows(rows)


if __name__=="__main__":
    main()
