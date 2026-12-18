"""Fit a local substituent-path residual on the original training partition."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from statistics import median
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr

from organic_chemistry_toolkit import predict_c_nmr, predict_h_nmr
from organic_chemistry_toolkit._shift_v2 import (
    _apply_v2, _backoff_keys, _contexts, _estimate, _path_features, _solvent,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v1110.shifts import _check
from v180.assigned import records
from v190.shift_compare import _index, _score


def _fit(rows, counts, scale):
    features = {k: j for j, k in enumerate(k for k in counts if counts[k] >= 15)}
    indices, offsets, y = [], [0], []
    for keys, error in rows:
        indices.extend(features[k] for k in keys if k in features)
        offsets.append(len(indices))
        y.append(error)
    X = csr_matrix((np.ones(len(indices)), indices, offsets), shape=(len(y), len(features)))
    X.sum_duplicates()
    y = np.array(y)
    # Robust ridge: downweight large errors, e.g. ambiguous assignments.
    residual = y
    for _ in range(3):
        weights = np.sqrt(scale / np.maximum(scale, np.abs(residual)))
        beta = lsqr(X.multiply(weights[:, None]), y * weights, damp=5, iter_lim=70)[0]
        residual = y - X @ beta
    return {k: (float(beta[j]), counts[k]) for k, j in features.items()}


def run(source, model, dest):
    _check(source, "831a31e78b004a308c7c40989e27d30698a34c506e722a91c78b6ed448fc4720")
    _check(model, "d0fa2e0e7665d306a88836edfe542c429d1e795d019b3cfe23098ddf53fce656")
    base = json.loads(model.read_text("utf8"))["estimates"]
    stats, rows, counts = Counter(), defaultdict(list), defaultdict(Counter)
    held = []
    for split, mol, sites in records(source, stats):
        solvent = _solvent(mol.GetProp("NMREDATA_SOLVENT")) if mol.HasProp("NMREDATA_SOLVENT") else ""
        if not split:
            held.append((mol, sites, solvent))
            continue
        stats["train"] += 1
        contexts = _contexts(mol)
        paths = dict(_path_features(mol, contexts))
        seen = defaultdict(set)
        for (kind, i), shifts in sites.items():
            result = _estimate(contexts[i], base[kind], solvent)
            if not result:
                backoff = base["backoff"][kind]
                result = next((backoff[k] for k in _backoff_keys(mol.GetAtomWithIdx(i)) if k in backoff), None)
            if result:
                seen[kind].update(paths[i])
                rows[kind].append((paths[i], median(shifts) - result[0]))
        for kind, keys in seen.items():
            counts[kind].update(keys)
    print(stats, len(held), flush=True)
    paths = {k: _fit(rows[k], counts[k], scale) for k, scale in (("H", .25), ("C", 2.5))}
    new = dict(base, paths=paths)
    with dest.open("x", encoding="utf8") as handle:
        json.dump(dict(format="octk-morgan-2", estimates=new), handle)
    for mol, sites, solvent in held:
        for k, predict in (("H", predict_h_nmr), ("C", predict_c_nmr)):
            if not any(kind == k for kind, _ in sites):
                continue
            frame = predict(mol)
            methods = {name: _index(_apply_v2(mol, frame, fit, solvent))
                       for name, fit in (("v2", base), ("paths", new))}
            _score(stats, k, sites, methods, solvent)
    for k in "HC":
        n = stats[k + " shared"]
        print(k, len(paths[k]), n, *(stats[k + " shared " + m] / n for m in ("v2", "paths")))
    print(stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    run(args.data / "nmrshiftdb2.nmredata.sd", args.data / "shift-model-v2-shell.json",
        args.data / "shift-model-v2-paths.json")
