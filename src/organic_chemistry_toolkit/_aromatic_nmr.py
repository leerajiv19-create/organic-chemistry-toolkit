"""Approximate benzene substituent effects and isolated-ring proton spectra."""

from collections import defaultdict
from itertools import combinations

import numpy as np
from rdkit import Chem


# Rounded teaching estimates (ortho, meta, para) relative to benzene.
# Curphy–Morrison additive model; aryloxy approximated by alkoxy.
_EFFECTS = [
    (Chem.MolFromSmarts("c" + pattern), increments)
    for pattern, increments in [
        ("[OH]", (-.50, -.10, -.40)),
        ("[OX2][#6;!$(C=O)]", (-.45, -.10, -.40)),
        ("[NH2]", (-.71, -.15, -.60)),
        ("[N+](=O)[O-]", (.90, .20, .35)),
        ("C#N", (.30, .10, .25)),
        ("C(=O)[O,N]", (.75, .10, .20)),
        ("[CH]=O", (.55, .15, .25)),
        ("C(=O)[#6]", (.60, .10, .20)),
        ("[CX4;!$([C]~[!#6])]", (-.17, -.09, -.17)),
        ("Cl", (.02, -.06, -.04)),
        ("Br", (.18, -.10, .00)),
        ("-c", (.25, .10, .04)),
    ]
]


def _rings(mol):
    """Skip fused aromatic carbons, heteroarenes and unknown substituents."""
    effects = {}
    for query, increment in _EFFECTS:
        for a, b, *_ in mol.GetSubstructMatches(query, uniquify=False):
            effects.setdefault((a, b), increment)
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if not all(a.GetIsAromatic() and a.GetAtomicNum() == 6 and not a.GetFormalCharge()
                   and sum(b.GetIsAromatic() for b in a.GetBonds()) == 2 for a in atoms):
            continue
        sites = [j for j, a in enumerate(atoms) if a.GetTotalNumHs() == 1]
        groups = {j: effects.get((a.GetIdx(), b.GetIdx())) for j, a in enumerate(atoms)
                  for b in a.GetNeighbors() if b.GetIdx() not in ring}
        if len(groups) + len(sites) == 6 and None not in groups.values():
            yield ring, sites, groups


def _distance(i, j):
    return min(abs(i - j), 6 - abs(i - j))


def _aryl_shifts(mol):
    estimates = {}
    for ring, sites, groups in _rings(mol):
        for i in sites:
            estimates[ring[i]] = round(7.36 + sum(
                effect[_distance(i, j) - 1] for j, effect in groups.items()), 2)
    return estimates


def _transitions(shifts, pairs, frequency):
    """Diagonalize ΣνIz + ΣJ(I·I) in fixed magnetization blocks, in Hz."""
    n = len(shifts)
    center = np.mean(shifts)
    offsets = (np.asarray(shifts) - center) * frequency
    lines = defaultdict(float)
    previous = {}
    for count in range(n + 1):
        states = (s for s in range(1 << n) if s.bit_count() == count)
        basis = {s: i for i, s in enumerate(states)}
        h = np.zeros((len(basis), len(basis)))
        raising = np.zeros((len(basis), len(previous)))
        for state, row in basis.items():
            z = np.array([(state >> i & 1) - .5 for i in range(n)])
            h[row, row] = offsets @ z
            for i, j, coupling in pairs:
                h[row, row] += coupling * z[i] * z[j]
                if z[i] != z[j]:
                    h[row, basis[state ^ (1 << i) ^ (1 << j)]] += coupling / 2
            for i in range(n):
                if state & (1 << i):
                    raising[row, previous[state ^ (1 << i)]] = 1
        energies, vectors = np.linalg.eigh(h)
        if previous:
            intensities = (vectors.T @ raising @ old_vectors) ** 2
            for a, b in zip(*np.where(intensities > 1e-10)):
                hz = round(float(energies[a] - old_energies[b]), 7)
                lines[hz] += intensities[a, b]
        previous, old_energies, old_vectors = basis, energies, vectors
    scale = n / sum(lines.values())
    return [(center + hz / frequency, area * scale) for hz, area in sorted(lines.items())]


def _ring_lines(mol, rows, frequency):
    shifts = {i: r.ppm for r in rows if r.environment == "aromatic" for i in r.atoms}
    if len(set(shifts.values())) < 2:
        return []
    lines = []
    for ring, sites, _ in _rings(mol):
        if not all(ring[i] in shifts for i in sites):
            continue
        ppm = [shifts[ring[i]] for i in sites]
        if len(set(ppm)) < 2:
            continue
        pairs = [(a, b, (8., 2., .5)[_distance(sites[a], sites[b]) - 1])
                 for a, b in combinations(range(len(sites)), 2)]
        lines.extend(_transitions(ppm, pairs, frequency))
    return lines
