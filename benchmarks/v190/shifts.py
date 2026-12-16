"""Fit and compare local shift models on the frozen V1.8.0 records."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from statistics import median
import sys

from rdkit import Chem

from organic_chemistry_toolkit._shift_v2 import _contexts, _features, _pair_class, _solvent

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v180.assigned import records


def _fit(rows):
    estimates = {}
    for level in range(9):
        pool = defaultdict(list)
        for local in rows:
            contributions = defaultdict(list)
            for residual, features in local:
                for key in features[level]:
                    contributions[key].append(residual)
            for key, values in contributions.items():
                pool[key].append(median(values))
        for key, values in pool.items():
            n = len(values)
            if n >= (8 if level < 4 else 4):
                shrink = (0, 5, 6, 12, 2, 2, 2, 10, 8)[level]
                estimates[key] = median(values) * n / (n + shrink), n
        for local in rows:
            for row in local:
                corrections = [estimates[k][0] for k in row[1][level] if k in estimates]
                if corrections:
                    row[0] -= sum(corrections) / len(corrections)
    return estimates


def _train(source, dest):
    stats = Counter()
    rows = {"H": [], "C": []}
    gaps = defaultdict(list)
    for split, mol, sites in records(source, stats):
        stats["train" if split else "test"] += 1
        if not split:
            continue
        solvent = _solvent(mol.GetProp("NMREDATA_SOLVENT")) if mol.HasProp("NMREDATA_SOLVENT") else ""
        stats[solvent or "pooled only"] += 1
        contexts = _contexts(mol)
        local = defaultdict(list)
        pairs = defaultdict(list)
        for (kind, i), vals in sites.items():
            context = contexts[i]
            local[kind].append([median(vals), tuple(_features(context, solvent))])
            atom = mol.GetAtomWithIdx(i)
            if kind == "H" and len(vals) == 2 and atom.GetTotalNumHs() == 2:
                pairs[i] = vals
        for kind, values in local.items():
            rows[kind].append(values)
        if pairs:
            centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
            grouped = defaultdict(list)
            for i, (lo, hi) in pairs.items():
                category = _pair_class(mol.GetAtomWithIdx(i))
                if centers or category == "vinyl":
                    for key in (contexts[i][4], contexts[i][0], "*"):
                        grouped[category + ":" + key].append(hi - lo)
            for key, values in grouped.items():
                gaps[key].append(median(values))
    print(stats, flush=True)
    estimates = {k: _fit(v) for k, v in rows.items()}
    estimates["P"] = {k: (median(v), len(v)) for k, v in gaps.items() if len(v) >= 8}
    print({k: len(v) for k, v in estimates.items()})
    with dest.open("x", encoding="utf8") as f:
        json.dump(dict(format="octk-morgan-2", estimates=estimates), f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("model", type=Path)
    args = parser.parse_args()
    _train(args.source, args.model)
