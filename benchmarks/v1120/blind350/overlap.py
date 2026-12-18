"""Optional second, post-key screen for prior input/output co-occurrence."""
from collections import defaultdict
from functools import lru_cache
import re
import json

from rdkit import rdBase

from score import HERE, RETRO, canonical, expected, load


@lru_cache(None)
def structure(token):
    try:
        return canonical(token, False)
    except ValueError:
        return None


def scan():
    rows = load(HERE/"first.json")["requests"]
    audit = load(HERE/"screen.json")
    keys = expected(rows)
    pairs = defaultdict(list)
    for k, (_,op,s,*rest) in rows.items():
        if k in audit["quarantine"] or keys[k] in ("?","-"):
            continue
        if op == "route":
            products = [rest[0]]
        elif op in RETRO or op=="product":
            products = keys[k].split("|")
        else:
            continue
        for product in products:
            if structure(s)!=structure(product):
                pairs[structure(s)].append((k, set(structure(product).split("."))))
    hits = {}
    with rdBase.BlockLogs():
        for path in audit["prior_files"]:
            text = (HERE.parents[1]/path).read_text(encoding="utf8", errors="replace")
            for number,line in enumerate(text.splitlines(),1):
                if len(line)>20000:
                    continue
                tokens = re.findall(r"(?<![\w])[BCFHNOPSIconbs\[][A-Za-z0-9@#()\[\]=+\\/-]*",line)
                mols = {structure(t) for t in tokens if 1<len(t)<200}
                for mol in mols.intersection(pairs):
                    for k,components in pairs[mol]:
                        if components<=mols:
                            hits.setdefault(k, f"{path}:{number}")
    return hits


if __name__ == "__main__":
    with (HERE/"additional_flags.json").open("x", encoding="utf8") as f:
        json.dump(scan(), f, sort_keys=True, indent=2)
        f.write("\n")
