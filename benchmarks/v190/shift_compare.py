"""Compare local V1.8.0, pooled V2 and solvent-aware V2 at held-out sites."""

import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path
from statistics import median
import sys

from organic_chemistry_toolkit import predict_h_nmr, predict_c_nmr
from organic_chemistry_toolkit._local_shifts import _model, _refine
from organic_chemistry_toolkit._shift_v2 import _refine_v2, _solvent

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v180.assigned import records
from v180.handbook import ATOMS, CASES


def _handbook(model):
    from rdkit import Chem

    for solvent in ("", "D2O"):
        errors = []
        for label, (smiles, values) in CASES.items():
            mol = Chem.MolFromSmiles(smiles)
            frame = _refine_v2(mol, predict_h_nmr(mol), model, solvent)
            shifts, _ = _index(frame)
            for i in sorted(set(ATOMS)):
                observed = sorted(v for j, v in zip(ATOMS, values) if j == i)
                pred = sorted(shifts[i])
                assert len(pred) == len(observed)
                errors.extend(abs(x-y) for x, y in zip(pred, observed))
            print(solvent, label, "H6", sorted(shifts[7]))
        print(solvent, "handbook", len(errors), "MAE", sum(errors)/len(errors))


def _index(frame):
    shifts = defaultdict(list)
    used = {}
    for row in frame.itertuples():
        for i in row.atoms:
            shifts[i].append(row.ppm)
            used[i] = row.method
    return shifts, used


def _score(stats, kind, sites, methods, solvent):
    for (nucleus, i), observed in sites.items():
        if nucleus != kind:
            continue
        size = len(observed)
        distinct = size == 2 and observed[0] != observed[1]
        errors = {}
        for name, (shifts, used) in methods.items():
            key = kind + " " + name
            pred = sorted(shifts[i])
            if not pred or not all(map(math.isfinite, pred)):
                stats[key + " omitted"] += size
                continue
            if len(pred) != size:
                pred = [median(pred)] * size
            error = sum(abs(x-y) for x, y in zip(pred, observed))
            errors[name] = error
            stats[key + " n"] += size
            stats[key + " model"] += size * (used[i] != "rule")
            stats[key + " error"] += error
            if distinct:
                stats[key + " distinct pairs"] += 1
                stats[key + " separated"] += pred[0] != pred[1]
                stats[key + " pair error"] += error
            elif size == 2 and pred[0] != pred[1]:
                stats[key + " equal split"] += 1
        if len(errors) == len(methods):
            stats[kind + " shared"] += size
            for name, error in errors.items():
                stats[kind + " shared " + name] += error
            if solvent and solvent in methods["v2"][1][i]:
                for group in ("adjusted", solvent):
                    stats[kind + " " + group + " n"] += size
                    for name, error in errors.items():
                        stats[kind + " " + group + " " + name] += error


def _evaluate(source, old, new):
    stats = Counter()
    estimates = _model(old)
    for split, mol, sites in records(source, stats):
        if split:
            continue
        stats["test"] += 1
        solvent = _solvent(mol.GetProp("NMREDATA_SOLVENT")) if mol.HasProp("NMREDATA_SOLVENT") else ""
        for kind, predictor in (("H", predict_h_nmr), ("C", predict_c_nmr)):
            if not any(n == kind for n, i in sites):
                continue
            stats[kind + " structures"] += 1
            base = predictor(mol)
            old_index = _index(_refine(mol, base, estimates))
            pooled = _index(_refine_v2(mol, base, new))
            adjusted = _index(_refine_v2(mol, base, new, solvent)) if solvent else pooled
            _score(stats, kind, sites, dict(v1=old_index, pooled=pooled, v2=adjusted), solvent)
    print(stats)
    for kind in "HC":
        for name in ("v1", "pooled", "v2"):
            key = kind + " " + name
            print(key, "MAE", stats[key + " error"] / stats[key + " n"],
                  "shared", stats[kind + " shared " + name] / stats[kind + " shared"],
                  "adjusted subset", stats[kind + " adjusted " + name] / max(1, stats[kind + " adjusted n"]))
            if kind == "H":
                print("distinct pairs", stats[key + " pair error"] / (2 * stats[key + " distinct pairs"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("--handbook-only", action="store_true")
    args = parser.parse_args()
    if args.handbook_only:
        _handbook(args.new)
    else:
        _evaluate(args.source, args.old, args.new)
