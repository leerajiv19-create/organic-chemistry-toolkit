"""Fit a local V2 backoff and compare on the frozen connectivity split."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys

from rdkit import Chem

from organic_chemistry_toolkit import predict_c_nmr, predict_h_nmr
from organic_chemistry_toolkit._shift_v2 import _apply_v2, _backoff_keys, _solvent

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v180.assigned import records
from v180.handbook import ATOMS, CASES
from v190.shift_compare import _index, _score


def _check(path, expected):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError(f"{path} does not match the frozen local benchmark")


def _fit(source):
    pool = {"H": defaultdict(list), "C": defaultdict(list)}
    stats = Counter()
    handbook = {Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)
                for s, _ in CASES.values()}
    for split, mol, sites in records(source, stats):
        if not split:
            continue
        stats["train"] += 1
        if Chem.MolToSmiles(mol, isomericSmiles=False) in handbook:
            stats["handbook connectivity in training"] += 1
        local = defaultdict(list)
        for (kind, i), values in sites.items():
            for key in _backoff_keys(mol.GetAtomWithIdx(i)):
                local[kind, key].append(median(values))
        for (kind, key), values in local.items():
            pool[kind][key].append(median(values))
    terms = {kind: {key: (median(values), len(values)) for key, values in group.items()
                    if len(values) >= 8} for kind, group in pool.items()}
    print(stats, {k: len(v) for k, v in terms.items()}, flush=True)
    return terms


def _handbook(model):
    for solvent in ("", "D2O"):
        errors = []
        for smiles, values in CASES.values():
            mol = Chem.MolFromSmiles(smiles)
            shifts, _ = _index(_apply_v2(mol, predict_h_nmr(mol), model, solvent))
            for i in sorted(set(ATOMS)):
                observed = sorted(x for j, x in zip(ATOMS, values) if i == j)
                errors.extend(abs(x-y) for x, y in zip(sorted(shifts[i]), observed, strict=True))
        print("handbook", solvent or "pooled", len(errors), sum(errors) / len(errors), flush=True)


def _evaluate(source, original, extended):
    stats = Counter()
    for split, mol, sites in records(source, stats):
        if split:
            continue
        stats["test"] += 1
        solvent = _solvent(mol.GetProp("NMREDATA_SOLVENT")) if mol.HasProp("NMREDATA_SOLVENT") else ""
        for kind, predict in (("H", predict_h_nmr), ("C", predict_c_nmr)):
            if not any(k == kind for k, i in sites):
                continue
            table = predict(mol)
            old = _index(_apply_v2(mol, table, original, solvent))
            new = _index(_apply_v2(mol, table, extended, solvent))
            methods = dict(v2=old, extended=new)
            _score(stats, kind, sites, methods, solvent)
            changed = {key: vals for key, vals in sites.items() if key[0] == kind
                       and "pooled shell" in new[1].get(key[1], "")}
            if changed:
                assert all(old[1][i] == "rule" for _, i in changed)
                subset = Counter()
                _score(subset, kind, changed, methods, "")
                stats.update({"backoff " + key: value for key, value in subset.items()})
    print(stats)
    for prefix in ("", "backoff "):
        for kind in "HC":
            key = prefix + kind + " shared"
            for name in ("v2", "extended"):
                print(key, name, stats[key], stats[key + " " + name] / stats[key])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--save", type=Path, help="Create a separate local JSON (never overwrite)")
    args = parser.parse_args()
    _check(args.source, "831a31e78b004a308c7c40989e27d30698a34c506e722a91c78b6ed448fc4720")
    _check(args.model, "dfbc2732f86a7454f8ef3727e217a5cc05a1593c80fde1d0bb75715c71962a73")
    baseline = json.loads(args.model.read_text(encoding="utf8"))["estimates"]
    candidate = dict(baseline, backoff=_fit(args.source))
    _handbook(baseline)
    _handbook(candidate)
    if args.save:
        with args.save.open("x", encoding="utf8") as stream:
            json.dump(dict(format="octk-morgan-2", estimates=candidate), stream)
    _evaluate(args.source, baseline, candidate)
