from rdkit import Chem
from collections import Counter
import numpy as np
import pandas as pd
from ._plots import _show, _subplots
from itertools import product
from .core import _mol_label, molecule
from .stereochemistry import _positive
from .planning import _syn_key, _syn_size

_ion_rules = [
    # Simple haloalkanoic acids: induction attenuates with distance from COOH.
    ("acid", "trihaloacetic acid", "[OH]C(=O)C([F,Cl])([F,Cl])[F,Cl]", -0.5, 1.5),
    ("acid", "alpha,alpha-dihalo acid", "[OH]C(=O)[CX4]([F,Cl])[F,Cl]", 0.5, 2),
    # Overlapping estimates: the small Cl/Br difference is solvent dependent.
    ("acid", "fluoroacetic acid", "[OH]C(=O)[CH2]F", 2.4, 2.9),
    ("acid", "chloroacetic acid", "[OH]C(=O)[CH2]Cl", 2.55, 3.05),
    ("acid", "bromoacetic acid", "[OH]C(=O)[CH2]Br", 2.6, 3.1),
    ("acid", "alpha-halo acid", "[OH]C(=O)[CX4][F,Cl,Br,I]", 2, 3.6),
    ("acid", "beta-halo acid", "[OH]C(=O)[CX4][CX4][F,Cl,Br,I]", 3.4, 4.6),
    ("acid", "gamma-halo acid", "[OH]C(=O)[CX4][CX4][CX4][F,Cl,Br,I]", 4, 5),
    ("acid", "alkanoic acid", "[OH]C(=O)[CH2][CX4]", 4.4, 5.2),
    ("acid", "carboxyl", "[OH]C=O", 3, 5),
    ("acid", "phenol", "[OH]c", 8, 11),
    ("acid", "thiol", "[SH]", 8, 11),
    ("acid", "alcohol", "[OH][CX4]", 15, 19),
    ("acid", "terminal alkyne", "[CH]#C", 23, 26),
    ("acid", "between two ketones", "[CX4;!H0](C(=O)[#6])C(=O)[#6]", 8, 11),
    ("acid", "alpha aldehyde", "[CX4;!H0][CH]=O", 16, 19),
    ("acid", "alpha ketone", "[CX4;!H0]C(=O)[#6]", 18, 22),
    ("acid", "alpha carbonyl", "[CX4;!H0]C=O", 17, 30),
    ("acid", "alpha nitrile", "[CX4;!H0]C#N", 24, 31),
    ("acid", "indolium C3 (restores aromaticity)", "[CH2]1C=[NH+]c2ccccc21", -4, 0),
    ("acid", "anilinium", "[NX4+;!H0]c", 3, 6),
    ("acid", "pyridinium-like", "[nH+]", 3, 8),
    ("acid", "alkylammonium", "[NX4+;!H0][CX4]", 9, 12),
    ("base", "amidine imine nitrogen", "[NX2;+0]=[CX3][NX3;+0;!$(NC=O);!$(NS=O)]", 10, 13),
    ("base", "aniline", "[NX3;+0;!$(NC=O);!$(NC=N)]c", 3, 6),
    ("base", "amine", "[NX3;+0;!$(NC=O);!$(NC=N);!$(NS=O);!$(N~[O,N])]", 9, 11),
    # Monosubstituted pyridines only. Para methoxy can donate by resonance;
    # at meta its inductive effect dominates. Ranges overlap near the midpoint.
    ("base", "pyridine", "[nH0;+0]1[cH][cH][cH][cH][cH]1", 4.8, 5.6),
    ("base", "3-methylpyridine", "[nH0;+0]1[cH]c([CH3])[cH][cH][cH]1", 5.2, 6.2),
    ("base", "4-methylpyridine", "[nH0;+0]1[cH][cH]c([CH3])[cH][cH]1", 5.5, 6.5),
    ("base", "3-alkoxypyridine", "[nH0;+0]1[cH]c(O[CX4])[cH][cH][cH]1", 4.3, 5.5),
    ("base", "4-alkoxypyridine", "[nH0;+0]1[cH][cH]c(O[CX4])[cH][cH]1", 6, 7.2),
    ("base", "3-chloropyridine", "[nH0;+0]1[cH]c(Cl)[cH][cH][cH]1", 2.3, 3.4),
    ("base", "pyridine-like", "[nH0;+0]", 2, 7),
]


def _phenol_range(m, oxygen):
    """Restrict substituent trends to a single, otherwise simple phenyl ring."""
    rings = m.GetRingInfo().AtomRings()
    ipso = next(a.GetIdx() for a in m.GetAtomWithIdx(oxygen).GetNeighbors() if a.GetIsAromatic())
    if len(rings) != 1 or len(rings[0]) != 6 or ipso not in rings[0]:
        return None
    ring = rings[0]
    if not all(m.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in ring):
        return None
    substituents = [(a, len(Chem.GetShortestPath(m, ipso, i)) - 1)
                    for i in ring if i != ipso for a in m.GetAtomWithIdx(i).GetNeighbors()
                    if a.GetIdx() not in ring and a.GetAtomicNum() != 1]
    if not substituents:
        return "phenol", 9.5, 10.5
    if all(a.GetAtomicNum() == 6 and a.GetTotalNumHs() == 3 for a, _ in substituents):
        return "methyl-substituted phenol", 9.9, 11.3
    if len(substituents) == 1 and substituents[0][0].GetAtomicNum() == 17:
        return "chlorophenol", 8.2, 9.8
    nitro = {hit[0] for hit in m.GetSubstructMatches(Chem.MolFromSmarts("[N+](=O)[O-]"))}
    if all(a.GetIdx() in nitro and distance in (1, 3) for a, distance in substituents):
        return {1: ("ortho/para nitrophenol", 6.5, 7.8),
                2: ("ortho/para dinitrophenol", 3.5, 5)}.get(len(substituents))
    return None


def pka_estimate(name):
    """Estimate class ranges, including protonated nitrogen acids. Midpoints are rough teaching values."""
    m = molecule(name)
    rows = {}
    for role, label, p, lo, hi in _ion_rules:
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(p)):
            site = (match[0], role)
            estimate = _phenol_range(m, match[0]) if label == "phenol" else None
            kind, low, high = estimate or (label, lo, hi)
            rows.setdefault(site, (*site, kind, low, high, (low + high) / 2))
    return pd.DataFrame(rows.values(), columns=["atom", "role", "class_name", "low", "high", "midpoint"])


def acidic_sites(name):
    """Return modeled H-donor atom indices and acid ranges."""
    return pka_estimate(name).query("role == 'acid'")


def basic_sites(name):
    """Return modeled nitrogen acceptors and conjugate-acid ranges."""
    return pka_estimate(name).query("role == 'base'")


def compare_acidity(names):
    """Compare class midpoints including weak alkane and alkylamine donors. Solvent matters; overlapping ranges do not establish an order."""
    tables = []
    for x in names:
        m = molecule(x)
        sites = acidic_sites(m)
        # Weak reference acids are not independent ionization sites for aqueous speciation.
        if sites.empty and all(a.GetAtomicNum() in (6, 7) and not a.GetFormalCharge()
                               and a.GetHybridization() == Chem.HybridizationType.SP3 for a in m.GetAtoms()):
            nitrogen = any(a.GetAtomicNum() == 7 for a in m.GetAtoms())
            label, lo, hi = ("alkylamine N–H", 35, 41) if nitrogen else ("alkane C–H", 45, 55)
            sites = pd.DataFrame(
                [(a.GetIdx(), "acid", label, lo, hi, (lo + hi) / 2) for a in m.GetAtoms()
                 if a.GetTotalNumHs() and a.GetAtomicNum() == (7 if nitrogen else 6)],
                columns=sites.columns,
            )
        elif sites.empty and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() for a in m.GetAtoms()):
            sites = pd.DataFrame(
                [(a.GetIdx(), "acid", "vinylic C–H", 42, 46, 44.0) for a in m.GetAtoms()
                 if a.GetTotalNumHs() and not a.GetIsAromatic() and a.GetHybridization() == Chem.HybridizationType.SP2],
                columns=sites.columns,
            )
        tables.append(sites.assign(compound=_mol_label(x)))
    return pd.concat(tables, ignore_index=True).sort_values("midpoint")


def protonation_states(name, pH=7, pKas=None):
    """Enumerate independent acid/base site states at pH, using midpoint estimates or atom-index pKa overrides. Maximum eight sites."""
    m = molecule(name)
    if any(a.GetFormalCharge() for a in m.GetAtoms()):
        raise ValueError("Start from uncharged functional groups")
    sites = list(pka_estimate(m).itertuples())
    if len(sites) > 8:
        raise ValueError("Maximum eight sites")
    rows = Counter()
    for states in product([0, 1], repeat=len(sites)):
        copy = Chem.Mol(m)
        prob = 1.0
        for r, ion in zip(sites, states):
            pka = (pKas or {}).get(r.atom, r.midpoint)
            sign = 1 if r.role == "base" else -1
            frac = 1 / (1 + 10.0 ** float(np.clip(sign * (pH - pka), -100, 100)))
            prob *= frac if ion else 1 - frac
            if ion:
                a = copy.GetAtomWithIdx(r.atom)
                a.SetNumExplicitHs(a.GetTotalNumHs() + sign)
                a.SetNoImplicit(True)
                a.SetFormalCharge(sign)
        Chem.SanitizeMol(copy)
        rows[_syn_key(copy)] += 100 * prob
    return pd.DataFrame(rows.most_common(), columns=["SMILES", "percent"])


def titration_curve(pKa, acid_M=0.1, acid_mL=25, base_M=0.1, *, show=True):
    """Monoprotic weak acid with strong base at 25 °C. Solve charge balance from 0 to two equivalents."""
    from scipy.optimize import brentq

    ka = 10.0 ** (-float(pKa))
    mol = _positive(acid_M) * _positive(acid_mL)
    rows = []
    for v in np.linspace(0, 2 * mol / _positive(base_M), 201):
        total = acid_mL + v

        def balance(ph):
            h = 10.0 ** (-ph)
            return h + v * base_M / total - 1e-14 / h - mol / total * ka / (ka + h)

        rows.append((v, brentq(balance, -4, 18)))
    t = pd.DataFrame(rows, columns=["base_mL", "pH"])
    if show:
        fig, ax = _subplots()
        ax.plot(t.base_mL, t.pH, color="#007d76")
        ax.set(xlabel="Base (mL)", ylabel="pH")
        _show(fig)
    return t


def isoelectric_point(pKas, initial_charge=1):
    """Mean of successive macroscopic pKa values flanking the neutral state. initial_charge is the fully protonated charge."""
    p = sorted(map(float, pKas))
    i = _syn_size(initial_charge, "initial_charge", 1)
    if i >= len(p):
        raise ValueError("Need two constants flanking net zero")
    return (p[i - 1] + p[i]) / 2
