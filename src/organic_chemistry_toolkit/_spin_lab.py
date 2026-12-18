"""Small coupled proton systems with supplied, signed couplings."""

import numpy as np
from rdkit import Chem

from ._aromatic_nmr import _transitions


def _distinct_methylene_h(mol, i):
    """Replace either H with D, identifying identical and mirror-related products."""
    probe = Chem.AddHs(mol, onlyOnAtoms=[i])
    carbon = probe.GetAtomWithIdx(i)
    hydrogens = [a for a in carbon.GetNeighbors() if a.GetAtomicNum() == 1]
    if len(hydrogens) != 2:
        return False
    hydrogens[0].SetIsotope(2)
    carbon.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    first = Chem.MolToSmiles(probe)
    carbon.InvertChirality()
    second = Chem.MolToSmiles(probe)
    for a in probe.GetAtoms():
        a.InvertChirality()
    return first not in (second, Chem.MolToSmiles(probe))


def _diastereotopic_sites(mol):
    """Deuterium replacement test at acyclic CH₂ next to a fixed stereocenter."""
    centers = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    if not centers or "?" in centers.values():
        return []
    sites = []
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 2 or atom.IsInRing()
                or atom.GetHybridization() != Chem.HybridizationType.SP3
                or not any(a.GetIdx() in centers for a in atom.GetNeighbors())):
            continue
        i = atom.GetIdx()
        if _distinct_methylene_h(mol, i):
            sites.append(i)
    return sites


def _abx_lines(shifts, couplings, frequency):
    """A and B are the two CH₂ protons; X is the neighboring proton."""
    if len(shifts) != 3 or not all(np.isfinite(x) and -10 <= x <= 30 for x in shifts):
        raise ValueError("Supply three finite proton shifts between −10 and 30 ppm.")
    if len(couplings) != 3 or not all(np.isfinite(j) and abs(j) <= 100 for j in couplings):
        raise ValueError("Supply signed JAB, JAX and JBX in Hz (maximum magnitude 100).")
    if not np.isfinite(frequency) or not 1 <= frequency <= 10000:
        raise ValueError("Use a proton frequency from 1 to 10,000 MHz.")
    pairs = [(0, 1, couplings[0]), (0, 2, couplings[1]), (1, 2, couplings[2])]
    return _transitions(shifts, pairs, frequency)


def _abx_plot(shifts, couplings, frequency, width):
    lines = _abx_lines(shifts, couplings, frequency)
    return _plot_lines(shifts, lines, frequency, width, "Coupled CH₂–CH fragment")


def _gissmo(filename):
    from pathlib import Path
    from xml.etree import ElementTree

    with Path(filename).expanduser().open("rb") as f:
        data = f.read(20_000_001)
    if len(data) > 20_000_000 or b"<!DOCTYPE" in data or b"\0" in data:
        raise ValueError("Expected a GISSMO XML file up to 20 MB.")
    root = ElementTree.fromstring(data)
    matrices = root.findall("coupling_matrix")
    if (root.tag != "spin_simulation" or len(matrices) != 1
            or root.findtext("num_split_matrices", "0") != "0"
            or root.findall(".//additional_coupling_constants/*")):
        raise ValueError("Use a single unsplit GISSMO matrix without external couplings.")
    matrix = matrices[0]
    nodes = matrix.findall("chemical_shifts_ppm/cs")
    shifts = {int(item.attrib["index"]): float(item.attrib["ppm"]) for item in nodes}
    n = len(nodes)
    if (not 1 <= n <= 8 or set(shifts) != set(range(1, n+1))
            or not all(-10 <= x <= 30 for x in shifts.values())):
        raise ValueError("Expected 1–8 proton shifts with consecutive indices starting at 1.")
    pairs = {}
    for item in matrix.findall("couplings_Hz/coupling"):
        i, j = sorted(int(item.attrib[key])-1 for key in ("from_index", "to_index"))
        value = float(item.attrib["value"])
        if not 0 <= i < j < n or not abs(value) <= 100 or (i, j) in pairs:
            raise ValueError("Invalid or duplicate GISSMO coupling.")
        pairs[i, j] = value
    label = f"{root.findtext('name')} ({root.findtext('ID')})"
    return label, [shifts[i+1] for i in range(n)], [(i, j, v) for (i, j), v in pairs.items()]


def _spin_plot(shifts, pairs, frequency, width, title):
    lines = _transitions(shifts, pairs, frequency)
    return _plot_lines(shifts, lines, frequency, width, title)


def _plot_lines(shifts, lines, frequency, width, title):
    from matplotlib.figure import Figure

    if not np.isfinite(width) or not .1 <= width <= 10:
        raise ValueError("Use a linewidth from 0.1 to 10 Hz.")
    # Add fine samples near every line, even at high field over a wide span.
    weights = [w for _, w in lines]
    half = width / (2 * frequency)
    pad = max(12 / frequency, 12 * half)
    cutoff = max(weights) * 1e-5
    visible = [x for x, w in lines if w >= cutoff]
    left, right = max(visible) + pad, min(visible) - pad
    ppm = np.unique(np.concatenate([
        np.linspace(right, left, 3001),
        *(x + half * np.linspace(-12, 12, 121) for x in visible),
    ]))
    y = np.zeros_like(ppm)
    for x, w in lines:
        lo, hi = np.searchsorted(ppm, [x - 100*half, x + 100*half])
        y[lo:hi] += w / (1 + ((ppm[lo:hi] - x) / half) ** 2)
    fig = Figure(figsize=(10, 4), layout="constrained")
    ax = fig.subplots()
    ax.plot(ppm, y / y.max(), color="#155e75", lw=1.4)
    ax.set(xlim=(left, right), ylim=(0, 1.2), yticks=[], xlabel="Chemical shift δ (ppm)",
           title=f"{title} · {len(shifts)}H · {frequency:g} MHz · FWHM {width:g} Hz")
    for x in sorted(set(shifts)):
        ax.axvline(x, ls=":", color="#79889a", lw=.8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    return fig
