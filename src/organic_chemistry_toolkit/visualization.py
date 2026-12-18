from rdkit.Chem import AllChem
from rdkit import Chem
from numbers import Integral
from math import comb
import numpy as np
from matplotlib.patches import Circle
from ._plots import _show, _subplots
from rdkit.Chem import rdMolTransforms
from .core import _embed_3d, _mol_label, _require_module, _validate_dihedral_atoms, molecule


def _newman_substituent_label(atom, bonded_to_idx):
    """Format a compact, readable substituent label for a Newman projection."""
    symbol = atom.GetSymbol()
    if symbol != "C":
        h_count = sum(n.GetSymbol() == "H" for n in atom.GetNeighbors())
        if h_count == 0:
            return symbol
        return f"{symbol}H" if h_count == 1 else f"{symbol}H{h_count}"

    neighbors = [n for n in atom.GetNeighbors() if n.GetIdx() != bonded_to_idx]
    heavy = [n for n in neighbors if n.GetSymbol() != "H"]
    h_count = len(neighbors) - len(heavy)
    if not heavy:
        return (
            "CH3" if h_count == 3 else f"CH{h_count}" if h_count > 1 else ("CH" if h_count == 1 else "C")
        )
    return f"C{atom.GetIdx()}"


def newman_projection(name, a, b, c, d, angle=180):
    """Draw a Newman projection looking down the b -> c bond at the given dihedral angle."""
    mol = _embed_3d(name, optimize=True, add_hs=True)
    a, b, c, d = _validate_dihedral_atoms(mol, a, b, c, d)

    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, a, b, c, d, float(angle))
    pos = conf.GetPositions()

    # Define viewing direction along b -> c
    z = pos[c] - pos[b]
    z = z / np.linalg.norm(z)

    x = pos[a] - pos[b]
    x = x - np.dot(x, z) * z
    x_norm = np.linalg.norm(x)
    if x_norm < 1e-8:
        raise ValueError("Reference atom 'a' is collinear with the b-c bond.")
    x = x / x_norm
    y = np.cross(z, x)

    def _angles_for(centre, other):
        items = []
        atom = mol.GetAtomWithIdx(centre)
        for neighbour in atom.GetNeighbors():
            idx = neighbour.GetIdx()
            if idx == other:
                continue
            v = pos[idx] - pos[centre]
            theta = float(np.arctan2(np.dot(v, y), np.dot(v, x)))
            items.append((theta, neighbour))
        return items

    front_items = _angles_for(b, c)
    back_items = _angles_for(c, b)

    # Slightly offset eclipsed back substituents so front and back bonds/labels remain legible
    front_angles = [theta for theta, _ in front_items]
    adjusted_back = []
    for theta, neighbour in back_items:
        if any(
            abs(np.arctan2(np.sin(theta - fa), np.cos(theta - fa))) < np.deg2rad(8)
            for fa in front_angles
        ):
            theta += np.deg2rad(7)
        adjusted_back.append((theta, neighbour))

    fig, ax = _subplots(figsize=(6, 6))
    circle = Circle((0, 0), 0.35, fill=False, linewidth=2, color="black")
    ax.add_patch(circle)

    for items, radius, lw, color in [
        (adjusted_back, 0.35, 2.0, "#334155"),
        (front_items, 0.0, 2.4, "black"),
    ]:
        for theta, neighbour in items:
            u = np.array([np.cos(theta), np.sin(theta)])
            start = radius * u
            end = 0.9 * u
            ax.plot([start[0], end[0]], [start[1], end[1]], color=color, linewidth=lw)
            label = _newman_substituent_label(neighbour, c if radius > 0 else b)
            label_r = 1.13 if radius > 0 else 1.07
            ax.text(
                label_r * u[0],
                label_r * u[1],
                label,
                ha="center",
                va="center",
                fontsize=14,
                color=color,
                fontweight="bold" if radius == 0 else "normal",
            )

    ax.scatter(0, 0, color="black", s=35, zorder=5)
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{_mol_label(name)} (C{b}→C{c}): {angle}°")
    _show(fig)


def chair_flip(name, n=100):
    """Compare opposite chair puckers of one saturated six-carbon ring side-by-side in 3D."""
    from .stereochemistry import _chair_pair

    py3Dmol = _require_module("py3Dmol", "%pip install py3Dmol")
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 2:
        raise ValueError("Number of conformers n must be an integer >= 2.")

    mol = Chem.AddHs(molecule(name))
    etkdg = getattr(AllChem, "ETKDGv3", AllChem.ETKDG)
    params = etkdg()
    params.randomSeed = 42
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=int(n), params=params)
    if not ids:
        raise ValueError(f"Could not generate 3D conformers for {_mol_label(name)!r}.")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
    else:
        results = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=500)

    energies = [(cid, energy) for cid, (status, energy) in zip(ids, results) if status == 0]
    if not energies:
        raise ValueError("No converged conformers found.")

    energies.sort(key=lambda x: x[1])
    (low_id, low_energy), (high_id, high_energy) = _chair_pair(mol, energies)
    diff = high_energy - low_energy

    print(f"Converged conformers: {len(energies)}/{len(ids)}")
    print(f"Lower chair (left):  {low_energy:.3f} kcal/mol")
    print(f"Flipped chair (right): {high_energy:.3f} kcal/mol")
    print(f"Energy difference:     {diff:.3f} kcal/mol")
    if diff < 0.05:
        print("Note: the two chairs have nearly identical energies.")

    viewer = py3Dmol.view(width=800, height=400, viewergrid=(1, 2))
    for i, cid in enumerate([low_id, high_id]):
        viewer.addModel(Chem.MolToMolBlock(mol, confId=cid), "mol", viewer=(0, i))
        viewer.setStyle({"stick": {}, "sphere": {"scale": 0.25}}, viewer=(0, i))
        viewer.zoomTo(viewer=(0, i))
    viewer.show()


def _multiplet_lines(couplings):
    """Expand [(n_neighbours, J_hz), ...] into relative (offset_hz, weight) lines."""
    lines = [(0.0, 1.0)]
    for neighbours, J in couplings:
        if isinstance(neighbours, bool) or not isinstance(neighbours, Integral) or neighbours < 0:
            raise ValueError("Neighbour counts must be non-negative integers.")
        J = float(J)
        if not np.isfinite(J) or J < 0:
            raise ValueError("Coupling constants J must be finite and non-negative.")
        next_lines = []
        for offset, weight in lines:
            for k in range(int(neighbours) + 1):
                shift_hz = offset + (k - neighbours / 2) * J
                w = weight * comb(int(neighbours), k) / (2 ** int(neighbours))
                next_lines.append((shift_hz, w))
        lines = next_lines
    return lines


def nmr_spectrum(peaks, frequency=400, linewidth=1):
    """Simulate a first-order ¹H NMR spectrum from peak tuples.

    Each peak is (shift_ppm, integration, neighbours, J_hz). For complex
    multiplets (e.g. dd), pass sequences like neighbours=[1, 1], J=[7.5, 2.0].
    """
    if frequency <= 0 or linewidth <= 0:
        raise ValueError("Frequency (MHz) and linewidth (Hz) must be positive.")

    parsed = []
    for shift, integration, neighbours, J in peaks:
        shift = float(shift)
        integration = float(integration)
        if not (np.isfinite(shift) and np.isfinite(integration)) or integration <= 0:
            raise ValueError("Chemical shifts must be finite and integrations positive.")
        if isinstance(neighbours, (list, tuple, np.ndarray)):
            J_seq = list(J) if isinstance(J, (list, tuple, np.ndarray)) else [J] * len(neighbours)
            if len(neighbours) != len(J_seq):
                raise ValueError("Length of neighbours and J lists must match.")
            couplings = list(zip(neighbours, J_seq))
        else:
            couplings = [(neighbours, J)]
        parsed.append((shift, integration, _multiplet_lines(couplings)))

    if not parsed:
        raise ValueError("Supply at least one peak.")

    min_ppm = min(0.0, min(s for s, _, _ in parsed) - 1.0)
    max_ppm = max(12.0, max(s for s, _, _ in parsed) + 1.0)
    n_points = int(max(30000, 2500 * (max_ppm - min_ppm)))
    ppm = np.linspace(min_ppm, max_ppm, n_points)
    spectrum = np.zeros_like(ppm)

    # The Lorentzian HWHM parameter is half the specified FWHM.
    width = linewidth / (2 * frequency)

    for shift, integration, lines in parsed:
        for offset_hz, weight in lines:
            centre = shift + offset_hz / frequency
            intensity = integration * weight
            spectrum += intensity * (width**2 / ((ppm - centre) ** 2 + width**2))

    fig, ax = _subplots(figsize=(12, 4))
    ax.plot(ppm, spectrum)
    ax.set(xlim=(max_ppm, min_ppm), xlabel="Chemical shift (ppm)", ylabel="Intensity",
           title=f"Simulated Proton NMR Spectrum ({frequency:g} MHz)", yticks=[])
    _show(fig)


def ir_spectrum(name):
    """Plot an approximate teaching IR transmittance spectrum from functional groups."""
    from ._ir_plot import _draw_ir, _ir_bands

    bands = _ir_bands(molecule(name))
    if not bands:
        print("No supported IR bands for this structure.")
        return
    for center, _, _, label in bands:
        print(f"{label}: {center} cm⁻¹")
    fig, ax = _subplots(figsize=(11, 4.6), layout="constrained")
    _draw_ir(ax, bands, title=f"Simulated IR · {_mol_label(name)}")
    _show(fig)
