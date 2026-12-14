"""Small acyclic structure search and one-to-one spectral matching."""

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


@lru_cache(maxsize=48)
def _trees(c, o):
    """Grow by one leaf, deduplicating constitutional isomers at each size."""
    if c == 1 and not o:
        return frozenset(["C"])
    structures = set()
    for element in ("C", "O"):
        if element == "C" and c == 1 or element == "O" and o == 0:
            continue
        for parent in _trees(c - (element == "C"), o - (element == "O")):
            m = Chem.MolFromSmiles(parent)
            for atom in m.GetAtoms():
                if not atom.GetTotalNumHs() or atom.GetSymbol() == element == "O":
                    continue
                child = Chem.RWMol(m)
                child.AddBond(atom.GetIdx(), child.AddAtom(Chem.Atom(element)), Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return frozenset(structures)


def _enumerate(info):
    atoms = info["atoms"]
    c, o = atoms.get("C", 0), atoms.get("O", 0)
    if set(atoms) - {"C", "H", "O"} or not c or c + o > 7 or o > 2 or info["unsaturation"] not in (0, 1):
        raise ValueError(
            "Auto search: C/H/O, ≤7 heavy atoms, ≤2 oxygen atoms and 0–1 unsaturations. Otherwise supply candidates."
        )
    trees = _trees(c, o)
    if not info["unsaturation"]:
        return trees
    structures = set()
    for s in trees:
        m = Chem.MolFromSmiles(s)
        for b in m.GetBonds():
            if b.GetBeginAtom().GetTotalNumHs() and b.GetEndAtom().GetTotalNumHs():
                child = Chem.Mol(m)
                child.GetBondWithIdx(b.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return structures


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
    n, k = len(peaks), len(signals)
    matrix = np.zeros((n + k, n + k))
    matrix[:n, k:] = 4
    matrix[n:, :k] = 3
    predicted = list(signals.itertuples())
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
    """Rank formula-matched structures by spectral penalties (lower is better). Enter 1H triples (ppm, splitting, H count), 13C ppm and IR cm⁻¹. Supply candidate SMILES for rings or larger molecules."""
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
    pool = _enumerate(info) if candidates is None else candidates
    if any(not isinstance(s, str) for s in pool):
        raise ValueError("Use SMILES strings for candidate structures.")
    scope = (
        "Acyclic C/H/O graphs only; no O–O bonds, rings or stereo enumeration."
        if candidates is None
        else "Only supplied candidates were searched."
    )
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
