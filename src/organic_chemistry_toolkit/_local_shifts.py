"""Optional local, data-derived shift estimates. No source data in the wheel."""

import json
from functools import lru_cache
from pathlib import Path

from rdkit.Chem import rdFingerprintGenerator as fp

from ._spin_lab import _diastereotopic_sites


def _keys(mol):
    """Morgan identifiers by center and radius, most specific first."""
    output = fp.AdditionalOutput()
    output.AllocateBitInfoMap()
    fp.GetMorganGenerator(radius=3, includeRedundantEnvironments=True).GetSparseCountFingerprint(
        mol, additionalOutput=output)
    keys = [[] for _ in mol.GetAtoms()]
    for code, locations in output.GetBitInfoMap().items():
        for i, radius in locations:
            if radius:
                keys[i].append(f"{radius}:{code}")
    return [sorted(k, reverse=True) for k in keys]


@lru_cache(maxsize=2)
def _load(path, modified):
    data = json.loads(path.read_text(encoding="utf8"))
    if data.get("format") != "octk-morgan-1":
        raise ValueError("Expected a local shift model built with benchmarks/v180/assigned.py.")
    return data["estimates"]


def _model(filename):
    path = Path(filename).expanduser().resolve()
    return _load(path, path.stat().st_mtime_ns)


def _refine(mol, table, estimates):
    import pandas as pd

    keys = _keys(mol)
    nucleus = "H" if "H" in table else "C"
    sites = set(_diastereotopic_sites(mol)) if nucleus == "H" else set()
    rows = []
    for row in table.to_dict("records"):
        ids = row["atoms"]
        i = ids[0]
        row.update(method="rule", support=0)
        if mol.GetAtomWithIdx(i).GetAtomicNum() == 6:
            for key in keys[i]:
                if nucleus + key in estimates and all(key in keys[j] for j in ids):
                    value, support = estimates[nucleus + key]
                    row.update(ppm=value, method="local r" + key[0], support=support)
                    break
        if len(ids) == 1 and i in sites:
            pair = next((estimates["P" + k] for k in keys[i] if "P" + k in estimates), None)
            if pair:
                (low, high), count = pair
                for shift in _pair_shifts(row, low, high):
                    rows.append(dict(row, ppm=shift, H=1, splitting="m", method="CH₂ pair", support=count))
                continue
        rows.append(row)
    if not rows:
        return table.copy()
    return pd.DataFrame(rows).sort_values("ppm", ascending=False, ignore_index=True)


def _pair_shifts(row, low, high):
    """Emit a calibrated pair once, without assigning shifts to structural faces."""
    label, sep, face = row["environment"].partition(" · face ")
    if not sep:
        return (low, high) if row["H"] == 2 else ()
    row["environment"] = label
    return (low, high) if face == "A" else ()
