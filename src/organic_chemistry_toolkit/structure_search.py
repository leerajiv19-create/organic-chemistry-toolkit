"""Bounded structure generation and assignment of observed spectral signals."""

from math import isfinite
from functools import lru_cache

from IPython.display import display
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors
from scipy.optimize import linear_sum_assignment

from .composition import formula_analysis, _parse_smiles
from .spectroscopy import predict_h_nmr, predict_c_nmr
from .laboratory import ir_compare


@lru_cache(maxsize=96)
def _trees(c, o, n=0, rings=0):
    """Grow neutral trees, treating a benzene ring as a six-site building block."""
    if rings == 1 and not (c or o or n):
        return frozenset(["c1ccccc1"])
    if c == 1 and not (o or n or rings):
        return frozenset(["C"])
    structures = set()
    counts = (c, o, n, rings)
    for i, element in enumerate(("C", "O", "N", "c1ccccc1")):
        if not counts[i] or (i in (0, 3) and c + rings == 1):
            continue
        remaining = list(counts)
        remaining[i] -= 1
        fragment = Chem.MolFromSmiles(element)
        for parent in _trees(*remaining):
            m = Chem.MolFromSmiles(parent)
            for atom in m.GetAtoms():
                if not atom.GetTotalNumHs() or (atom.GetSymbol() == element == "O"):
                    continue
                child = Chem.RWMol(Chem.CombineMols(m, fragment))
                child.AddBond(atom.GetIdx(), m.GetNumAtoms(), Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return frozenset(structures)


def _halogenate(trees, element):
    structures = set()
    for parent in trees:
        m = Chem.MolFromSmiles(parent)
        for atom in m.GetAtoms():
            if atom.GetTotalNumHs() and atom.GetAtomicNum() == 6:
                child = Chem.RWMol(m)
                child.AddBond(atom.GetIdx(), child.AddAtom(Chem.Atom(element)), Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return structures


def _double_bonds(trees, *, allow_triples=False):
    structures = set()
    for s in trees:
        m = Chem.MolFromSmiles(s)
        for b in m.GetBonds():
            if b.GetBeginAtom().GetIsAromatic() or b.GetEndAtom().GetIsAromatic():
                continue
            order = b.GetBondType()
            if order != Chem.BondType.SINGLE and not (allow_triples and order == Chem.BondType.DOUBLE):
                continue
            if b.GetBeginAtom().GetTotalNumHs() and b.GetEndAtom().GetTotalNumHs():
                child = Chem.Mol(m)
                child.GetBondWithIdx(b.GetIdx()).SetBondType(
                    Chem.BondType.TRIPLE if order == Chem.BondType.DOUBLE else Chem.BondType.DOUBLE
                )
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return structures


def _monocycles(trees):
    rings = set()
    for s in trees:
        m = Chem.MolFromSmiles(s)
        ends = [a.GetIdx() for a in m.GetAtoms() if a.GetTotalNumHs()]
        for pos, i in enumerate(ends):
            for j in ends[pos + 1:]:
                if m.GetBondBetweenAtoms(i, j) or all(m.GetAtomWithIdx(k).GetAtomicNum() == 8 for k in (i, j)):
                    continue
                child = Chem.RWMol(m)
                child.AddBond(i, j, Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                rings.add(Chem.MolToSmiles(child))
    return rings


def _enumerate(info):
    atoms, dbe = info["atoms"], info["unsaturation"]
    c, o, n = (atoms.get(x, 0) for x in ("C", "O", "N"))
    elements = set(atoms) - {"H"}
    halogens = ("F", "Cl", "Br", "I")
    if c and elements <= {"C", "O"} and c + o <= 7 and o <= 2 and dbe in (0, 1):
        trees = _trees(c, o)
        return (_double_bonds(trees) if dbe else trees), "Acyclic C/H/O; no O–O bonds."
    if c and elements <= {"C", "O"} and c + o <= 6 and o <= 2 and dbe == 2:
        trees = _trees(c, o)
        acyclic = _double_bonds(_double_bonds(trees), allow_triples=True)
        return acyclic | _double_bonds(_monocycles(trees)), (
            "C/H/O: two double bonds, one triple bond or one ring plus a double bond. "
            "No bicyclics or O–O bonds; formal graphs may be strained or unstable."
        )
    if 1 <= c <= 6 and elements == {"C", "N"} and n == 1 and dbe == 0:
        return _trees(c, 0, 1), "Saturated acyclic monoamines."
    if (1 <= c <= 5 and elements <= {"C", *halogens} and dbe == 0
            and 1 <= sum(atoms.get(x, 0) for x in halogens) <= 3):
        trees = _trees(c, 0)
        for symbol in halogens:
            for _ in range(atoms.get(symbol, 0)):
                trees = _halogenate(trees, symbol)
        return trees, "Saturated acyclic haloalkanes."
    if elements <= {"C", "O"} and dbe in (4, 5, 8, 9):
        rings = int(dbe // 4)
        side = c - 6 * rings
        if 0 <= side and side + o <= 4 and o <= 2:
            trees = _trees(side, o, rings=rings)
            return (_double_bonds(trees) if dbe % 4 else trees), (
                f"Assumes {rings} separate benzene ring(s), acyclic side chains, no O–O bonds. "
                "Other ring systems and unsaturation patterns excluded."
            )
    raise ValueError(
        "Auto search: small C/H/O (0–2 DBE), saturated monoamines or haloalkanes, "
        "or one/two benzene rings with small C/H/O substituents. Otherwise supply candidates."
    )


_multiplets = dict(
    singlet="s",
    doublet="d",
    triplet="t",
    quartet="q",
    quintet="quint",
    sextet="sext",
    septet="sept",
    octet="oct",
    multiplet="m",
    exchange="exchange",
)


def _number(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError("Use finite numeric peak values.")
    return float(x)


def _proton(peak):
    if not isinstance(peak, (tuple, list)) or len(peak) != 3:
        raise ValueError("Use (ppm, splitting, proton count) per proton signal.")
    ppm, m, h = peak
    m = str(m).strip().lower()
    m = _multiplets.get(m, m)
    if m not in {*_multiplets.values(), "?"} or _number(h) <= 0:
        raise ValueError("Use positive integrations and a splitting such as 's', 'triplet' or '?'.")
    return _number(ppm), m, h


def _cost(peak, signal, proton):
    ppm, m, h = peak
    reasons = []
    penalty = 0
    if signal.ppm_range:
        lo, hi = signal.ppm_range
        distance = max(lo - ppm, 0, ppm - hi)
        if distance:
            penalty += min(5, 1 + distance / (0.4 if proton else 10))
            reasons.append(f"outside {lo}–{hi} ppm")
    else:
        penalty += 2
        reasons.append("unknown shift range")
    if proton:
        if abs(h - signal.H) > 0.25:
            penalty += min(4, abs(h - signal.H) * 2)
            reasons.append(f"expected {signal.H} H")
        if m not in ("?", signal.splitting) and signal.splitting != "exchange":
            penalty += 1 if "m" in (m, signal.splitting) else 2
            reasons.append("expected " + signal.splitting)
    return penalty, ", ".join(reasons)


def _match(peaks, signals, nucleus):
    # Dummy rows and columns permit both missing and extra signals even
    # when the measured and calculated signal counts happen to coincide.
    predicted = list(signals.itertuples())
    if nucleus == "1H":
        aromatic = [s for s in predicted if s.environment == "aromatic"]
        region = [p for p in peaks if 6.4 <= p[0] <= 8.6]
        if (len(aromatic) > 1 and len(region) == 1 and region[0][1] == "m"
                and abs(sum(s.H for s in aromatic) - region[0][2]) <= 0.25):
            # Only collapse a single envelope accounting for *all* aromatic H.
            # The individual predicted environments remain intact in predict_h_nmr.
            predicted = [s for s in predicted if s.environment != "aromatic"]
            predicted.append(aromatic[0]._replace(
                atoms=tuple(sorted(i for s in aromatic for i in s.atoms)),
                environment="aromatic envelope", H=sum(s.H for s in aromatic), splitting="m",
            ))
    n, k = len(peaks), len(predicted)
    matrix = np.zeros((n + k, n + k))
    matrix[:n, k:] = 4
    matrix[n:, :k] = 3
    why = {}
    for i, p in enumerate(peaks):
        for j, s in enumerate(predicted):
            matrix[i, j], why[i, j] = _cost(p, s, nucleus == "1H")
    for i, j in zip(*linear_sum_assignment(matrix)):
        if i >= n and j >= k:
            continue
        s = predicted[j] if j < k else None
        yield dict(
            spectrum=nucleus,
            observed=(peaks[i] if nucleus == "1H" else peaks[i][0]) if i < n else None,
            atoms=s.atoms if s else (),
            environment=s.environment if s else None,
            expected=s.ppm_range if s else None,
            penalty=matrix[i, j],
            issue="missing peak" if i >= n else "extra peak" if j >= k else why[i, j],
        )


def solve_spectra(formula, h_nmr=None, c_nmr=None, ir=None, *, candidates=None, top=5, show=False):
    """Rank structures by spectral penalties (lower is better). Enter 1H triples (ppm, splitting, H count), 13C ppm and IR cm⁻¹. Check scope for assumed ring systems. A single aromatic multiplet can cover multiple sites."""
    info = formula_analysis(formula)
    if type(top) != int or not 1 <= top <= 100:
        raise ValueError("Choose top from 1 to 100.")
    for seq in (h_nmr, c_nmr, ir, candidates):
        if seq is not None and not isinstance(seq, (list, tuple)):
            raise ValueError("Enter lists of signals or structures.")
    h = [_proton(p) for p in h_nmr or []]
    c = [(_number(p), None, None) for p in c_nmr or []]
    bands = [_number(p) for p in ir or []]
    if not (h or c or bands) or any(p <= 0 for p in bands):
        raise ValueError("Enter spectral data; IR values must be positive.")
    if candidates is None:
        pool, scope = _enumerate(info)
        scope += " No stereoisomer enumeration."
    else:
        pool, scope = candidates, "Only supplied candidates were searched."
    if any(not isinstance(s, str) for s in pool):
        raise ValueError("Use SMILES strings for candidate structures.")
    structures = {}
    rejected = []
    for s in sorted(pool):
        m = _parse_smiles(s)
        if (
            rdMolDescriptors.CalcMolFormula(m) != info["formula"]
            or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        ):
            rejected.append(s)
            continue
        key = Chem.MolToSmiles(m)
        structures[key] = Chem.MolFromSmiles(key)
    results = []
    details = {}
    for key, m in structures.items():
        rows = []
        if h:
            rows.extend(_match(h, predict_h_nmr(m), "1H"))
        if c:
            rows.extend(_match(c, predict_c_nmr(m), "13C"))
        if bands:
            matches = ir_compare(bands, m)["consistent"]
            for band in bands:
                labels = matches.loc[matches["Observed (cm⁻¹)"] == band, "Possible assignment"].tolist()
                rows.append(
                    dict(
                        spectrum="IR",
                        observed=band,
                        environment=" / ".join(labels),
                        penalty=0 if labels else 3,
                        issue="" if labels else "unassigned band",
                    )
                )
        details[key] = rows
        results.append(
            dict(
                smiles=key,
                penalty=round(sum(r["penalty"] for r in rows), 6),
                conflicts=sum(bool(r["issue"]) for r in rows),
            )
        )
    results.sort(key=lambda r: (r["penalty"], r["smiles"]))
    leaders = [r["smiles"] for r in results if r["penalty"] == results[0]["penalty"]]
    selected = results[:top]
    if show and selected:
        display(
            Draw.MolsToGridImage(
                [structures[r["smiles"]] for r in selected[:12]],
                legends=[f"{r['smiles']} | penalty {r['penalty']:.2f}" for r in selected[:12]],
                molsPerRow=3,
            )
        )
    return dict(
        status="no candidates"
        if not leaders
        else "tie"
        if len(leaders) > 1
        else "conflicts"
        if results[0]["conflicts"]
        else "best fit",
        scope=scope,
        searched=len(results),
        rejected=rejected,
        leaders=leaders,
        candidates=pd.DataFrame(selected, columns=["smiles", "penalty", "conflicts"]),
        assignments=pd.DataFrame(
            [dict(smiles=r["smiles"], **a) for r in selected for a in details[r["smiles"]]]
        ),
        note="Relative penalties, not probabilities. Assumes complete supplied NMR lists, absolute H counts and first-order splitting. IR checks entered bands only. Symmetry, exchange and overlapping peaks can obscure assignments. Atom indices refer to the returned SMILES.",
    )
