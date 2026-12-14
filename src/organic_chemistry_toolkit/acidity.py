from rdkit import Chem
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from itertools import product
from .core import _mol_label, molecule
from .stereochemistry import _positive
from .planning import _syn_key, _syn_size

_ion_rules = [
    ("acid", "carboxyl", "[OH]C=O", 3, 5),
    ("acid", "phenol", "[OH]c", 8, 11),
    ("acid", "thiol", "[SH]", 8, 11),
    ("acid", "alcohol", "[OH][CX4]", 15, 19),
    ("acid", "terminal alkyne", "[CH]#C", 23, 26),
    ("acid", "alpha carbonyl", "[CX4;!H0]C=O", 17, 30),
    ("base", "aniline", "[NX3;+0;!$(NC=O)]c", 3, 6),
    ("base", "amine", "[NX3;+0;!$(NC=O);!$(NS=O);!$(N~[O,N])]", 9, 11),
    ("base", "pyridine-like", "[nH0;+0]", 2, 7),
]


def pka_estimate(name):
    """Return first matching class per site and role, approximate pKa bounds and midpoints. Neutral inputs only."""
    m = molecule(name)
    rows = {}
    for role, label, p, lo, hi in _ion_rules:
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(p)):
            rows.setdefault((match[0], role), (match[0], role, label, lo, hi, (lo + hi) / 2))
    return pd.DataFrame(rows.values(), columns=["atom", "role", "class_name", "low", "high", "midpoint"])


def acidic_sites(name):
    """Return modeled H-donor atom indices and acid ranges."""
    return pka_estimate(name).query("role == 'acid'")


def basic_sites(name):
    """Return modeled nitrogen acceptors and conjugate-acid ranges."""
    return pka_estimate(name).query("role == 'base'")


def compare_acidity(names):
    """Sort acid sites by class midpoint; overlapping ranges do not establish an order."""
    return pd.concat(
        [acidic_sites(x).assign(compound=_mol_label(x)) for x in names], ignore_index=True
    ).sort_values("midpoint")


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
        t.plot(x="base_mL", y="pH", color="#007d76")
        plt.show()
    return t


def isoelectric_point(pKas, initial_charge=1):
    """Mean of successive macroscopic pKa values flanking the neutral state. initial_charge is the fully protonated charge."""
    p = sorted(map(float, pKas))
    i = _syn_size(initial_charge, "initial_charge", 1)
    if i >= len(p):
        raise ValueError("Need two constants flanking net zero")
    return (p[i - 1] + p[i]) / 2
