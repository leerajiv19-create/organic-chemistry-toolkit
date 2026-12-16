from rdkit import Chem
from collections import Counter
from rdkit.Chem import Descriptors
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from itertools import product
from .planning import _syn_size
from .laboratory import ir_compare
from .core import molecule

_shift_rules = [
    ("ester formyl", "[CH](=O)O[#6]", (7.8, 8.6), (155, 164)),
    ("carboxyl derivative", "[C](=O)[O,N]", (8, 8.6), (155, 185)),
    ("aldehyde", "[CH]=O", (9, 10.5), (190, 205)),
    ("ketone", "[C]=O", None, (195, 220)),
    ("aromatic", "c", (6.4, 8.6), (105, 160)),
    ("vinyl", "C=C", (4.5, 6.8), (100, 155)),
    ("alkynyl", "C#C", (1.8, 3.2), (65, 95)),
    ("nitrile", "C#N", None, (110, 125)),
    ("epoxide carbon", "[CX4;r3]1OC1", (2.2, 3.5), (35, 65)),
    ("ester methoxy", "[CH3]OC=O", (3.5, 4.1), (49, 55)),
    ("cyclic ether methylene", "[CX4H2;r5]@[O;r5]@[CX4]", (3.2, 4.5), (55, 85)),
    ("ether methine", "[CX4H1]O[CX4]", (3.4, 4.2), (60, 90)),
    ("ether methylene", "[CX4H2]O[CX4]", (3.2, 3.8), (55, 80)),
    ("C–O", "[CX4]O", (3.2, 4.5), (50, 90)),
    ("C–N", "[CX4]N", (2.1, 3.6), (25, 65)),
    ("gem-dichloride", "[CX4H1](Cl)Cl", (5.2, 6.5), (60, 90)),
    ("alkyl fluoride", "[CX4H2]F", (4.1, 4.8), (70, 95)),
    ("alkyl bromide", "[CX4H2]Br", (3.1, 3.7), (20, 45)),
    ("C–halogen", "[CX4][Cl,Br,F,I]", (2.5, 4.8), (10, 95)),
    ("acyl methyl", "[CH3]C=O", (1.9, 2.7), (15, 35)),
    ("allylic methylene", "[CH2]C=C", (1.6, 3.1), (15, 45)),
    ("alpha carbonyl", "[CX4]C=O", (1.9, 2.7), (15, 55)),
    ("benzylic / allylic", "[CX4][$([c]),$(C=C)]", (1.6, 3.1), (15, 50)),
    ("alkyl", "[CX4]", (0.7, 1.9), (5, 55)),
    ("acid OH", "[OH]C=O", (10, 13), None),
    ("OH", "[OH]", (0.5, 7), None),
    ("NH", "[NH,NH2,NH3]", (0.5, 10), None),
    ("SH", "[SH]", (1, 4), None),
]


def _signals(name, protons):
    m = molecule(name)
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    env = {}
    for label, p, h, c in _shift_rules:
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(p), uniquify=False):
            env.setdefault(match[0], (label, h if protons else c))
    rows = []
    for rank in sorted(set(ranks)):
        ids = tuple(i for i, r in enumerate(ranks) if r == rank)
        i = ids[0]
        a = m.GetAtomWithIdx(i)
        nh = a.GetTotalNumHs()
        if (protons and not nh) or (not protons and a.GetAtomicNum() != 6):
            continue
        label, window = env.get(i, ("unmodelled", None))
        multiplicity = "exchange"
        if a.GetAtomicNum() == 6:
            neighbors = [
                b
                for b in a.GetNeighbors()
                if b.GetAtomicNum() == 6 and ranks[b.GetIdx()] != rank and b.GetTotalNumHs()
            ]
            n = sum(b.GetTotalNumHs() for b in neighbors)
            multiplicity = (
                "m"
                if len({ranks[b.GetIdx()] for b in neighbors}) > 1 or label in ("aromatic", "vinyl")
                else ["s", "d", "t", "q", "quint", "sext", "sept", "oct"][n] if n < 8 else "m"
            )
        rows.append(
            [
                ids,
                label,
                window,
                np.mean(window) if window else np.nan,
                nh * len(ids) if protons else len(ids),
                multiplicity if protons else nh,
            ]
        )
    return pd.DataFrame(
        rows,
        columns=[
            "atoms",
            "environment",
            "ppm_range",
            "ppm",
            "H" if protons else "C",
            "splitting" if protons else "attached_H",
        ],
    ).sort_values("ppm", ascending=False, ignore_index=True)


def predict_h_nmr(name):
    """Estimate proton ranges, midpoints, integrations and simple first-order splitting by graph environment."""
    return _signals(name, True)


def predict_c_nmr(name):
    """Estimate carbon ranges and attached H counts. Midpoints are drawing coordinates, not fitted predictions."""
    return _signals(name, False)


def dept_spectrum(name, angle=135, *, show=True):
    """Return ideal DEPT phases for 45, 90 or 135 degrees and optionally plot a stick diagram."""
    if angle not in (45, 90, 135):
        raise ValueError("Choose 45, 90 or 135")
    t = predict_c_nmr(name)
    t["phase"] = [
        {45: [0, 1, 1, 1, 0], 90: [0, 1, 0, 0, 0], 135: [0, 1, -1, 1, 0]}[angle][n] for n in t.attached_H
    ]
    if show:
        fig, ax = plt.subplots(figsize=(8, 2.6))
        ax.axhline(0, color="grey", lw=0.7)
        ax.vlines(t.ppm, 0, t.phase, color="#007d76", lw=2)
        ax.set(xlim=(225, 0), ylim=(-1.2, 1.2), xlabel="13C / ppm", title=f"DEPT-{angle} · ideal phases")
        plt.show()
    return t


def _correlations(name, mode, show):
    h = predict_h_nmr(name)
    y = h if mode == "COSY" else predict_c_nmr(name)
    dist = Chem.GetDistanceMatrix(molecule(name))
    offsets = {"COSY": {1}, "HSQC": {0}, "HMBC": {1, 2}}[mode]
    rows = []
    for i, a in h.iterrows():
        for j, b in y.iterrows():
            if mode == "COSY" and (i == j or "exchange" in (a.splitting, b.splitting)):
                continue
            links = sorted({int(dist[u, v]) for u in a.atoms for v in b.atoms} & offsets)
            if links:
                rows.append(
                    [
                        a.atoms,
                        b.atoms,
                        a.ppm,
                        b.ppm,
                        tuple(n + (2 if mode == "COSY" else 1) for n in links),
                    ]
                )
    t = pd.DataFrame(rows, columns=["H_sites", "partner_sites", "x", "y", "bonds"])
    if show:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.scatter(t.x, t.y, marker="x", color="#007d76")
        ax.set(
            xlim=(13, 0),
            ylim=(13 if mode == "COSY" else 225, 0),
            xlabel="1H / ppm",
            ylabel=("1H" if mode == "COSY" else "13C") + " / ppm",
            title=mode + " · possible correlations",
        )
        plt.show()
    return t


def cosy(name, *, show=True):
    """Show three-bond H–H paths between distinct, nonexchangeable graph environments."""
    return _correlations(name, "COSY", show)


def hsqc(name, *, show=True):
    """Show direct H–C links with approximate chemical shifts."""
    return _correlations(name, "HSQC", show)


def hmbc(name, *, show=True):
    """Show candidate two- and three-bond H–C correlations."""
    return _correlations(name, "HMBC", show)


def isotope_pattern(name, max_shift=8, *, show=True):
    """Convolve natural isotope abundances by nominal mass, including H and fixed labels. Keep bins through lightest + max_shift."""
    table = Chem.GetPeriodicTable()
    limit = _syn_size(max_shift, "max_shift", 0)
    p = np.array([1.0])
    base = 0
    for a in Chem.AddHs(molecule(name)).GetAtoms():
        z = a.GetAtomicNum()
        if a.GetIsotope():
            base += a.GetIsotope()
            continue
        vals = {
            i: table.GetAbundanceForIsotope(z, i) / 100
            for i in range(1, 301)
            if table.GetAbundanceForIsotope(z, i)
        }
        if not vals:
            raise ValueError("No natural abundance data for " + a.GetSymbol())
        lo = min(vals)
        base += lo
        p = np.convolve(p, [vals.get(i, 0) for i in range(lo, max(vals) + 1)])[: limit + 1]
    if not p.max():
        raise ValueError("Increase max_shift")
    t = pd.DataFrame(
        {"nominal_mass": base + np.arange(len(p)), "probability": p, "relative": 100 * p / p.max()}
    )
    if show:
        plt.figure(figsize=(7, 2.5))
        plt.vlines(t.nominal_mass, 0, t.relative, color="#007d76", lw=3)
        plt.xlabel("Nominal mass / Da")
        plt.ylabel("Relative intensity")
        plt.show()
    return t


def formula_from_mass(mass, ppm=5, limits=None):
    """Enumerate neutral, closed-shell CHNO(S, halogen) formulae within ppm; limits map symbols to maximum counts."""
    from .stereochemistry import _positive

    mass = _positive(mass)
    tol = mass * _positive(ppm) / 1e6
    limits = {"C": 40, "H": 82, "N": 6, "O": 12} if limits is None else dict(limits)
    if set(limits) - set("C H N O S F Cl Br I".split()) or "H" not in limits:
        raise ValueError("Include H; supported: C H N O S F Cl Br I")
    pt = Chem.GetPeriodicTable()
    weights = {x: pt.GetMostCommonIsotopeMass(pt.GetAtomicNumber(x)) for x in limits}
    order = sorted(set(limits) - {"H"})
    maxima = {x: min(_syn_size(v, x, 0), int((mass + tol) / weights[x])) for x, v in limits.items()}
    import math

    if math.prod(v + 1 for v in maxima.values()) > 50000000:
        raise ValueError("Narrow element limits")
    rows = []
    for counts in product(*(range(maxima[x] + 1) for x in order)):
        f = Counter(dict(zip(order, counts)))
        subtotal = sum(f[x] * weights[x] for x in order)
        for h in range(
            max(0, math.ceil((mass - tol - subtotal) / weights["H"])),
            min(maxima["H"], int((mass + tol - subtotal) / weights["H"])) + 1,
        ):
            f["H"] = h
            dbe = 1 + f["C"] + (f["N"] - h - sum(f[x] for x in ("F", "Cl", "Br", "I"))) / 2
            if dbe < 0 or not dbe.is_integer():
                continue
            exact = subtotal + h * weights["H"]
            formula = "".join(
                x + (str(f[x]) if f[x] > 1 else "")
                for x in ["C", "H"] + sorted(set(order) - {"C"})
                if f[x]
            )
            rows.append((formula, exact, 1e6 * (exact - mass) / mass, dbe))
    return pd.DataFrame(rows, columns=["formula", "mass", "error_ppm", "DBE"]).sort_values(
        "error_ppm", key=abs, ignore_index=True
    )


def spectral_consistency(name, *, mass=None, h_ppm=None, c_ppm=None, ir=None):
    """Compare supplied neutral exact mass, shift lists and IR bands with one structure; overlaps are not unique assignments."""
    from .stereochemistry import _positive

    out = {}
    if mass is not None:
        expected = Descriptors.ExactMolWt(molecule(name))
        out["mass_error_ppm"] = 1e6 * (_positive(mass) - expected) / expected
    for k, values, t in [("H", h_ppm, predict_h_nmr(name)), ("C", c_ppm, predict_c_nmr(name))]:
        if values is not None:
            out[k] = pd.DataFrame(
                [
                    (
                        v,
                        [
                            r.atoms
                            for r in t.itertuples()
                            if r.ppm_range and r.ppm_range[0] <= v <= r.ppm_range[1]
                        ],
                    )
                    for v in values
                ],
                columns=["ppm", "possible_sites"],
            )
    if ir is not None:
        out["IR"] = ir_compare(ir, name)
    return out
