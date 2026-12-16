"""Build a local environment model and evaluate a connectivity-disjoint split."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from statistics import median

from rdkit import Chem, rdBase

from organic_chemistry_toolkit._local_shifts import _keys, _refine
from organic_chemistry_toolkit import predict_h_nmr, predict_c_nmr


def assignments(raw):
    # NMReDATA indices are one-based in the explicit-H connection table.
    labels = {}
    for line in raw.GetProp("NMREDATA_ASSIGNMENT").splitlines():
        items = line.rstrip("\\").split(", ")
        if len(items) >= 3 and all(i.isdecimal() for i in items[2:]):
            labels[items[0]] = items[1], [int(i)-1 for i in items[2:]]
    for nucleus, field in (("H", "NMREDATA_1D_1H"), ("C", "NMREDATA_1D_13C")):
        if not raw.HasProp(field):
            continue
        for line in raw.GetProp(field).splitlines():
            match = re.match(r"^([-.\d]+), L=(s\d+)\b", line)
            if not match or match[2] not in labels:
                continue
            value, ids = labels[match[2]]
            if value != match[1]:
                continue
            ppm = float(value)
            if not (-10 <= ppm <= (30 if nucleus == "H" else 300)):
                continue
            for i in ids:
                if not 0 <= i < raw.GetNumAtoms():
                    continue
                atom = raw.GetAtomWithIdx(i)
                if atom.GetSymbol() != nucleus:
                    continue
                if nucleus == "H":
                    if atom.GetDegree() != 1:
                        continue
                    atom = atom.GetNeighbors()[0]
                if atom.GetSymbol() == "C":
                    yield nucleus, atom.GetIdx(), ppm


def records(path, stats):
    seen = set()
    with rdBase.BlockLogs():
        for raw in Chem.ForwardSDMolSupplier(str(path), removeHs=False):
            stats["read"] += 1
            if raw is None or not raw.HasProp("NMREDATA_ASSIGNMENT"):
                continue
            if raw.GetNumAtoms() > 160 or len(Chem.GetMolFrags(raw)) != 1:
                continue
            values = defaultdict(list)
            for kind, index, ppm in assignments(raw):
                values[kind, index].append(ppm)
            if not values:
                continue
            for atom in raw.GetAtoms():
                atom.SetIntProp("_source", atom.GetIdx())
            mol = Chem.RemoveHs(raw)
            if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
                continue
            identity = Chem.MolToSmiles(mol, isomericSmiles=False)
            if identity in seen:
                continue
            seen.add(identity)
            split = int(sha256(identity.encode()).hexdigest()[:8], 16) % 5
            sites = {}
            for a in mol.GetAtoms():
                for kind in "HC":
                    vals = values.get((kind, a.GetIntProp("_source")))
                    if vals and len(vals) <= (a.GetTotalNumHs() if kind == "H" else 1):
                        sites[kind, a.GetIdx()] = sorted(vals)
            if sites:
                yield split, mol, sites


def train(path, dest):
    pool = defaultdict(list)
    stats = Counter()
    for split, mol, sites in records(path, stats):
        stats["train" if split else "test"] += 1
        if not split:
            continue
        keys = _keys(mol)
        # Each connectivity contributes once per environment.
        local = defaultdict(list)
        for (kind, i), vals in sites.items():
            for k in keys[i]:
                local[kind + k].append(median(vals))
                if kind == "H" and len(vals) == 2 and mol.GetAtomWithIdx(i).GetTotalNumHs() == 2:
                    local["P" + k].append(vals)
        for key, values in local.items():
            if key.startswith("P"):
                pool[key].append(tuple(map(median, zip(*values))))
            else:
                pool[key].append(median(values))
    estimates = {}
    for k, vals in pool.items():
        if len(vals) >= 8:
            value = list(map(median, zip(*vals))) if k.startswith("P") else median(vals)
            if k.startswith("P") and value[1] - value[0] < .02:
                continue
            estimates[k] = value, len(vals)
    with dest.open("x", encoding="utf8") as f:
        json.dump(dict(format="octk-morgan-1", estimates=estimates), f)
    print(stats, len(estimates), "environments", flush=True)


def evaluate(path, model):
    from organic_chemistry_toolkit._local_shifts import _model
    estimates = _model(model)
    stats = Counter()
    for split, mol, sites in records(path, stats):
        if split:
            continue
        for kind, predictor in (("H", predict_h_nmr), ("C", predict_c_nmr)):
            if not any(n == kind for n, i in sites):
                continue
            base = predictor(mol)
            refined = _refine(mol, base, estimates)
            stats[kind + " structures"] += 1
            for name, frame in (("rule", base), ("local", refined)):
                predictions = defaultdict(list)
                for r in frame.itertuples():
                    for i in r.atoms:
                        predictions[i].append(r.ppm)
                for (n, i), observed in sites.items():
                    if n != kind:
                        continue
                    k = kind + " " + name
                    pred = sorted(predictions[i])
                    if not pred or not all(map(math.isfinite, pred)):
                        stats[k + " omitted"] += len(observed)
                        continue
                    if len(pred) != len(observed):
                        pred = [median(pred)] * len(observed)
                    stats[k + " n"] += len(observed)
                    stats[k + " error"] += sum(abs(x-y) for x, y in zip(pred, observed))
                    if len(observed) == 2 and observed[0] != observed[1]:
                        stats[k + " pairs"] += 1
                        stats[k + " separated"] += pred[0] != pred[1]
    print(stats)
    for k in ("H rule", "H local", "C rule", "C local"):
        if stats[k + " n"]:
            print(k, "MAE", round(stats[k + " error"]/stats[k + " n"], 4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--evaluate", action="store_true")
    args = parser.parse_args()
    (evaluate if args.evaluate else train)(args.source, args.model)
