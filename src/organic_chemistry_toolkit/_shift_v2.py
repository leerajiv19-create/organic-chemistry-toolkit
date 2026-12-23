"""Optional local shift calibration; see benchmarks/{v190,v1110}/shifts.md."""

from functools import lru_cache
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as fp


_SOLVENTS = ("CDCl3", "D2O", "DMSO-d6", "CD3OD", "acetone-d6", "CCl4", "C5D5N", "C6D6")
_ALIASES = {s.lower(): s for s in _SOLVENTS}
_ALIASES.update({"dmso-d6, c2d6so": "DMSO-d6", "(cd3)2so": "DMSO-d6",
                 "(cd3)2co": "acetone-d6", "c2d6so": "DMSO-d6"})


def _solvent(text):
    import unicodedata

    label = unicodedata.normalize("NFKC", text).strip().rstrip("\\").lower()
    return _ALIASES.get(label.replace("‐", "-").replace("–", "-"), "")


def _exchange_keys(mol, solvent):
    """Prefer specific N/O environments; never pool different charge or H counts."""
    from ._local_shifts import _keys

    atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() in (7, 8) and a.GetTotalNumHs()]
    if not atoms:
        return {}
    shells = _keys(mol)
    result = {}
    for a in atoms:
        i = a.GetIdx()
        prefix = f"{a.GetSymbol()}:{a.GetFormalCharge()}:{a.GetTotalNumHs()}:"
        keys = [prefix + k for k in shells[i]]
        result[i] = (["sol:" + solvent + ":" + k for k in keys] if solvent else []) + keys
    return result


def _contexts(mol):
    """Center, ring strain, neighboring groups and successively larger shells."""
    out = fp.AdditionalOutput()
    out.AllocateBitInfoMap()
    fp.GetMorganGenerator(radius=4, includeRedundantEnvironments=True).GetSparseCountFingerprint(
        mol, additionalOutput=out)
    codes = [[""] * 5 for _ in mol.GetAtoms()]
    for code, locations in out.GetBitInfoMap().items():
        for i, radius in locations:
            codes[i][radius] = str(code)
    neighbors = [[n.GetIdx() for n in a.GetNeighbors()] for a in mol.GetAtoms()]
    result = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        i = atom.GetIdx()
        _, first, second, third, fourth = codes[i]
        ring = next((r for r in range(3, 8) if atom.IsInRingSize(r)), 0)
        # Partial shells can transfer even if no example matches the full shell.
        alpha = tuple(sorted({codes[j][1] for j in neighbors[i]}))
        beta = tuple(sorted({codes[k][1] for j in neighbors[i] for k in neighbors[j]
                             if k != i and k not in neighbors[i]}))
        result[i] = (first, str(ring), alpha, beta, second, third, fourth)
    return result


def _features(context, solvent):
    first, ring, alpha, beta, second, third, fourth = context
    yield ("1:" + first,)
    yield ("R:" + first + ":" + ring,)
    yield tuple("A:" + first + ":" + k for k in alpha)
    yield tuple("B:" + first + ":" + k for k in beta)
    yield ("2:" + second,)
    yield ("3:" + third,)
    yield ("4:" + fourth,)
    yield (solvent + ":" + first,) if solvent else ()
    yield (solvent + ":" + second,) if solvent else ()


def _pair_class(atom):
    if atom.GetHybridization() == Chem.HybridizationType.SP2:
        return "vinyl"
    return "ring" if atom.IsInRing() else "chain"


def _backoff_keys(atom):
    """Pool rare first shells without losing bond order or heteroatom identity."""
    center = (f"{atom.GetHybridization()}:{atom.GetFormalCharge()}:"
              f"{atom.GetTotalNumHs()}:{int(atom.IsInRing())}")
    detailed, simple = [], []
    for bond in atom.GetBonds():
        other = bond.GetOtherAtom(atom)
        label = f"{bond.GetBondType()}:{other.GetAtomicNum()}:{other.GetFormalCharge()}"
        simple.append(label)
        detailed.append(f"{label}:{other.GetHybridization()}")
    for shell in (detailed, simple):
        yield center + "/" + "/".join(sorted(shell))


def _pair_sites(mol):
    """Terminal alkene with different substituents, or D replacement at sp3 CH₂."""
    centers = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                             useLegacyImplementation=False))
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False, includeAtomMaps=False)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 2:
            continue
        i = atom.GetIdx()
        if _pair_class(atom) == "vinyl":
            partner = atom.GetNeighbors()[0]
            if (partner.GetAtomicNum() == 6 and partner.GetTotalDegree() == 3
                    and mol.GetBondBetweenAtoms(i, partner.GetIdx()).GetBondType() == Chem.BondType.DOUBLE):
                groups = [ranks[n.GetIdx()] for n in partner.GetNeighbors() if n.GetIdx() != i]
                groups.extend([-1] * partner.GetTotalNumHs())
                if len(set(groups)) == 2:
                    yield i
            continue
        if (not centers or "?" in centers.values()
                or atom.GetHybridization() != Chem.HybridizationType.SP3):
            continue
        probe = Chem.AddHs(mol, onlyOnAtoms=[i])
        carbon = probe.GetAtomWithIdx(i)
        hydrogens = [a for a in carbon.GetNeighbors() if a.GetAtomicNum() == 1]
        if len(hydrogens) != 2:
            continue
        hydrogens[0].SetIsotope(2)
        carbon.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        first = Chem.MolToSmiles(probe)
        carbon.InvertChirality()
        second = Chem.MolToSmiles(probe)
        for a in probe.GetAtoms():
            a.InvertChirality()
        if first not in (second, Chem.MolToSmiles(probe)):
            yield i


@lru_cache(maxsize=2)
def _load(path, modified):
    data = json.loads(path.read_text(encoding="utf8"))
    if data.get("format") != "octk-morgan-2":
        raise ValueError("Expected a local shift model built with benchmarks/v190/shifts.py.")
    return data["estimates"]


def _estimate(context, estimates, solvent):
    value = 0.
    support = None
    method = "local v2 r1"
    for level, keys in enumerate(_features(context, solvent)):
        hits = [estimates[k] for k in keys if k in estimates]
        if not hits:
            if not level:
                return None
            continue
        value += sum(v for v, n in hits) / len(hits)
        support = min([n for v, n in hits] + ([support] if support else []))
        if 4 <= level <= 6:
            method = "local v2 r" + str(level - 2)
        elif level >= 7:
            method = method.split(" + ")[0] + " + " + solvent
    return value, support, method


def _refine_v2(mol, table, filename, solvent="", *, split_pairs=True):
    path = Path(filename).expanduser().resolve()
    model = _load(path, path.stat().st_mtime_ns)
    return _apply_v2(mol, table, model, solvent, split_pairs=split_pairs)


def _path_features(mol, contexts):
    """Count short substituent paths, retaining the bonding pattern along each path."""
    graph = [[] for _ in mol.GetAtoms()]
    for atom in mol.GetAtoms():
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            graph[atom.GetIdx()].append((other.GetIdx(), f"{bond.GetBondTypeAsDouble():g}/"
                                         f"{other.GetAtomicNum()}/{other.GetTotalNumHs()}/"
                                         f"{int(other.GetHybridization())}/{other.GetFormalCharge()}"))
    for i, context in contexts.items():
        keys = []
        stack = [(i, (i,), "")]
        while stack:
            j, seen, prefix = stack.pop()
            for k, label in graph[j]:
                if k in seen:
                    continue
                path = prefix + "|" + label
                if len(seen) >= 2:
                    keys.append(context[0] + path)
                if len(seen) < 4:
                    stack.append((k, seen + (k,), path))
        yield i, keys


def _neighborhoods(mol, solvent):
    """Partial substituent environments by bond distance, including NH and OH."""
    out = fp.AdditionalOutput()
    out.AllocateBitInfoMap()
    fp.GetMorganGenerator(radius=2, includeRedundantEnvironments=True).GetSparseCountFingerprint(
        mol, additionalOutput=out)
    shells = [[0, 0, 0] for _ in mol.GetAtoms()]
    for code, locations in out.GetBitInfoMap().items():
        for i, radius in locations:
            shells[i][radius] = code
    neighbors = [{n.GetIdx() for n in a.GetNeighbors()} for a in mol.GetAtoms()]
    for atom in mol.GetAtoms():
        if not atom.GetTotalNumHs() or atom.GetAtomicNum() not in (6, 7, 8):
            continue
        i = atom.GetIdx()
        center = f"{atom.GetSymbol()}{atom.GetTotalNumHs()}:{atom.GetHybridization()}:{int(atom.GetIsAromatic())}"
        first = str(shells[i][1])
        keys = [center, first, "r2:" + str(shells[i][2])]
        if solvent:
            keys.extend((solvent + center, solvent + first))
        layer = seen = {i}
        for d in range(1, 6):
            layer = set().union(*(neighbors[j] for j in layer)) - seen
            if not layer:
                break
            seen = seen | layer
            for j in sorted(layer):
                for radius, code in enumerate(shells[j]):
                    suffix = f":{d}:{radius}:{code}"
                    keys.append(center + suffix)
                    if radius == 1:
                        keys.append(first + suffix)
        yield i, sorted(keys)


def _apply_v2(mol, table, model, solvent, *, split_pairs=True):
    import pandas as pd

    solvent = _solvent(solvent)
    kind = "H" if "H" in table else "C"
    backoff = model.get("backoff", {}).get(kind, {})
    sites = set(_pair_sites(mol)) if kind == "H" and split_pairs else set()
    exchange = model.get("exchange", {}) if kind == "H" and solvent not in ("D2O", "CD3OD") else {}
    keys = _exchange_keys(mol, solvent) if exchange else {}
    contexts = _contexts(mol)
    corrections = model.get("paths", {}).get(kind, {})
    features = dict(_path_features(mol, contexts)) if corrections else {}
    offsets = model.get("neighborhoods", {}) if kind == "H" else {}
    neighborhoods = dict(_neighborhoods(mol, solvent)) if offsets else {}
    rows = []
    for row in table.to_dict("records"):
        ids = row["atoms"]
        i = ids[0]
        row.update(method="rule", support=0)
        if i in keys and all(keys.get(j) == keys[i] for j in ids):
            for key in keys[i]:
                if key in exchange:
                    value, support = exchange[key]
                    medium = solvent if key.startswith("sol:") else "pooled"
                    row.update(ppm=value, support=support, method="local NH/OH " + medium)
                    break
        if i in contexts and all(contexts.get(j) == contexts[i] for j in ids):
            result = _estimate(contexts[i], model[kind], solvent)
            if result is None and backoff:
                for key in _backoff_keys(mol.GetAtomWithIdx(i)):
                    if key in backoff:
                        value, support = backoff[key]
                        result = value, support, "local v2 pooled shell"
                        break
            if result:
                value, support, method = result
                terms = [corrections[k] for k in features.get(i, ()) if k in corrections]
                if terms:
                    value += sum(delta for delta, _ in terms)
                    support = min(support, *(n for _, n in terms))
                    method += " + paths"
                row.update(ppm=value, support=support, method=method)
        if (i in neighborhoods and row["method"] != "rule"
                and all(neighborhoods.get(j) == neighborhoods[i] for j in ids)):
            hits = [k for k in neighborhoods[i] if k in offsets]
            terms = [offsets[k] for k in hits]
            if terms:
                row["ppm"] += sum(v for v, _ in terms)
                row["support"] = min(row["support"], *(n for _, n in terms))
                row["method"] += " + neighbors"
                if solvent and solvent not in row["method"] and any(k.startswith(solvent) for k in hits):
                    row["method"] += " + " + solvent
        if (len(ids) == 1 and i in sites and row["method"] != "rule"
                and (row["H"] == 2 or " · face " in row["environment"])):
            prefix = _pair_class(mol.GetAtomWithIdx(i)) + ":"
            pair = next((model["P"][prefix + k] for k in
                         (contexts[i][4], contexts[i][0], "*") if prefix + k in model["P"]), None)
            if pair and pair[0] >= .02:
                from ._local_shifts import _pair_shifts

                gap, n = pair
                for shift in _pair_shifts(row, row["ppm"] - gap / 2, row["ppm"] + gap / 2):
                    rows.append(dict(row, ppm=shift, H=1, splitting="m",
                                     method=row["method"] + " CH₂ pair", support=min(n, row["support"])))
                continue
        rows.append(row)
    if not rows:
        return table.copy()
    return pd.DataFrame(rows).sort_values("ppm", ascending=False, ignore_index=True)
