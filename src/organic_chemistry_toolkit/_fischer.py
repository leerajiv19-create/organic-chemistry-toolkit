"""Local tetrahedral parity for open-chain Fischer projections."""

from numbers import Integral

from rdkit import Chem
from rdkit.Chem import Draw

from ._plots import _show, _subplots
from .core import molecule


_CW = Chem.ChiralType.CHI_TETRAHEDRAL_CW
_CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CCW
_GROUPS = {
    "*C": "CH3", "*CC": "CH2CH3", "*CO": "CH2OH", "*CS": "CH2SH", "*C=O": "CHO",
    "*C(=O)O": "COOH", "*C(=O)CO": "C(=O)CH₂OH", "*C(=O)[O-]": "COO−", "*C#N": "CN",
    "*O": "OH", "*[O-]": "O−", "*OC": "OCH3", "*N": "NH2",
    "*[NH3+]": "NH3+", "*S": "SH", "*c1ccccc1": "Ph",
    "*F": "F", "*Cl": "Cl", "*Br": "Br", "*I": "I",
    "*[H]": "H", "*[2H]": "D", "*[3H]": "T",
}


def _validate(mol, backbone):
    try:
        path = list(backbone)
    except TypeError as exc:
        raise ValueError("Pass a sequence of backbone atom indices.") from exc
    if any(isinstance(i, bool) or not isinstance(i, Integral) or not 0 <= i < mol.GetNumAtoms()
           for i in path):
        raise ValueError(f"Use integer backbone indices from 0 to {mol.GetNumAtoms() - 1}.")
    path = list(map(int, path))
    if len(path) < 3 or len(set(path)) != len(path):
        raise ValueError("A backbone needs at least three distinct atoms without repeats.")
    if any(mol.GetBondBetweenAtoms(i, j) is None for i, j in zip(path, path[1:])):
        raise ValueError("Consecutive backbone atoms must be bonded.")
    return path


def _eligible(atom):
    return (not atom.IsInRing() and atom.GetTotalDegree() == 4
            and atom.GetHybridization() == Chem.HybridizationType.SP3
            and atom.GetChiralTag() in (_CW, _CCW, Chem.ChiralType.CHI_UNSPECIFIED)
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in atom.GetBonds()))


def _choose(mol, internal, potential):
    """Walk only through acyclic atoms; ring groups can terminate a path."""
    atoms = list(mol.GetAtoms())
    carbon = [a.GetAtomicNum() == 6 for a in atoms]
    neighbors = [[n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() > 1] for a in atoms]
    best, path = (), []
    for top, atom in enumerate(atoms):
        if atom.GetAtomicNum() <= 1:
            continue
        # Prefer a carbonyl (especially a carboxyl group) at the top.
        oxidation = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()
                        if b.GetOtherAtom(atom).GetAtomicNum() in (7, 8, 9, 16, 17, 35, 53))
        chain = [top]
        stack = [(i, 1, 0, 0, int(carbon[top])) for i in neighbors[top] if i in internal]
        while stack:
            i, depth, tagged, sites, carbons = stack.pop()
            del chain[depth:]
            chain.append(i)
            tagged += atoms[i].GetChiralTag() in (_CW, _CCW)
            sites += i in potential
            carbons += carbon[i]
            for j in neighbors[i]:
                if j == chain[-2]:
                    continue
                score = (tagged, sites, carbons + carbon[j], carbon[top] + carbon[j],
                         carbon[top], oxidation, len(chain))
                if score > best:
                    best, path = score, chain + [j]
                if j in internal:
                    stack.append((j, depth + 1, tagged, sites, carbons))
    return path


def _labels(mol, centers):
    """Cut external groups with a dummy attachment so root valence is preserved."""
    roots = {n.GetIdx() for i in centers for n in mol.GetAtomWithIdx(i).GetNeighbors()
             if n.GetIdx() not in centers}
    cuts = [b.GetIdx() for b in mol.GetBonds()
            if (b.GetBeginAtomIdx() in centers) != (b.GetEndAtomIdx() in centers)]
    fragments = Chem.FragmentOnBonds(mol, cuts, dummyLabels=[(0, 0)] * len(cuts))
    labels = {None: "H"}
    for indices in Chem.GetMolFrags(fragments):
        group_roots = roots.intersection(indices)
        if not group_roots:
            continue
        group = Chem.MolFragmentToSmiles(fragments, atomsToUse=indices)
        i, = group_roots
        labels[i] = _GROUPS.get(group, f"{mol.GetAtomWithIdx(i).GetSymbol()}[{i}]")
    return labels


def _row(atom, top, bottom, labels, potential):
    i = atom.GetIdx()
    # RDKit stores tetrahedral parity in bond order with a virtual H last.
    order = [n.GetIdx() for n in atom.GetNeighbors()] + [None] * atom.GetTotalNumHs()
    sides = [n for n in order if n not in (top, bottom)]
    row = dict(atom=i, left=None, right=None)
    tag = atom.GetChiralTag()
    if tag not in (_CW, _CCW):
        groups = sorted(labels[n] for n in sides)
        if i in potential or groups[0] != groups[1]:
            return dict(row, status="unspecified" if i in potential else "unordered", groups=groups)
        return dict(row, status="equivalent", left=groups[0], right=groups[1])

    # With vertical bonds away, (top, left, bottom, right) has CW parity.
    # A single swap reverses it; CIP rankings never enter the calculation.
    permutation = [order.index(n) for n in (top, sides[0], bottom, sides[1])]
    odd = sum(a > b for k, a in enumerate(permutation) for b in permutation[k + 1:]) % 2
    if (tag == _CCW) != bool(odd):
        sides.reverse()
    left, right = sides
    return dict(row, status="specified", left=labels[left], right=labels[right],
                left_atom=left, right_atom=right)


def _chain_rows(mol, path, potential):
    """Resolve local parity along an ordered chain without relying on CIP labels."""
    labels = _labels(mol, set(path[1:-1]))
    rows = [_row(mol.GetAtomWithIdx(i), a, b, labels, potential)
            for a, i, b in zip(path, path[1:], path[2:])]
    return labels, rows


def _draw(mol, report, numbering):
    rows = report["rows"]
    path = report["backbone"]
    n = len(rows)
    if rows:
        fig, (ax, structure) = _subplots(1, 2, figsize=(10, max(4, n * .7 + 2)))
        ax.axis("off")
        ax.set(xlim=(-3, 3), ylim=(-.5, n + 1.5), title="Fischer projection")
        ax.plot([0, 0], [.25, n + .75], color="black", lw=2)
        for y, key in ((n + 1, "top"), (0, "bottom")):
            ax.text(0, y, report[key], ha="center", va="center", fontsize=14)
        for y, row in zip(range(n, 0, -1), rows):
            i = row["atom"]
            atom = mol.GetAtomWithIdx(i)
            if row["left"] is None:
                prefix = "?  " if row["status"] == "unspecified" else ""
                ax.text(0, y, prefix + " / ".join(row["groups"]), ha="center", va="center",
                        color="darkred", backgroundcolor="white", fontsize=13)
            else:
                ax.plot([-1, 1], [y, y], color="black", lw=2)
                ax.text(-1.1, y, row["left"], ha="right", va="center", fontsize=13)
                ax.text(1.1, y, row["right"], va="center", fontsize=13)
            if atom.GetAtomicNum() != 6 or atom.GetIsotope() or atom.GetFormalCharge():
                symbol = atom.GetSmarts().replace("@", "")
                ax.text(0, y + .30, symbol, ha="center", backgroundcolor="white")
            if numbering:
                ax.text(2.95, y, f"#{i}", ha="right", va="center", color="gray")
        note = "Horizontal: toward you   •   Vertical: away"
        if any("groups" in r for r in rows):
            note += "\n/ = unordered groups; ? = unspecified stereo"
        ax.text(.5, -.04, note, transform=ax.transAxes, ha="center", va="top")
    else:
        fig, structure = _subplots(figsize=(7, 4))
        fig.suptitle("Structure only — no Fischer projection\n" + report["reason"], fontsize=11)

    options = Draw.MolDrawOptions()
    options.addAtomIndices = bool(numbering or report.get("indexed_groups"))
    structure.imshow(Draw.MolToImage(mol, size=(800, 520), options=options,
                                     highlightAtoms=path))
    structure.axis("off")
    if rows:
        title = "Highlighted backbone"
        if report.get("indexed_groups"):
            title += "\n[i] identifies a group by its root atom"
        if report["outside_centers"]:
            title += "\nOther tetrahedral sites are shown only here"
        structure.set_title(title)
    _show(fig)


def _project(name, numbering, backbone):
    mol = molecule(name)
    if not mol.GetNumAtoms():
        raise ValueError("An empty molecule has no atoms to project.")
    mol.RemoveAllConformers()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    path = _validate(mol, backbone) if backbone is not None else None
    internal = {a.GetIdx() for a in mol.GetAtoms() if _eligible(a)}
    potential = {s.centeredOn for s in Chem.FindPotentialStereo(mol)
                 if s.type == Chem.StereoType.Atom_Tetrahedral}
    reason = None
    if len(Chem.GetMolFrags(mol)) != 1:
        reason = "Select one connected molecule."
    elif any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in mol.GetStereoGroups()):
        reason = "Relative or mixture stereochemistry cannot define a single absolute projection."
    elif path is not None and not internal.issuperset(path[1:-1]):
        reason = "Internal atoms must be non-ring tetrahedral sites with four single bonds."
    else:
        if path is None and potential and not potential.intersection(internal):
            reason = "All potential tetrahedral stereocenters lie outside supported open chains."
        elif path is None:
            path = _choose(mol, internal, potential)
            if not path:
                reason = "No open chain with a non-ring tetrahedral interior and two heavy-atom ends."
    report = dict(backbone=path or [], rows=[], reason=reason)
    if not reason:
        labels, rows = _chain_rows(mol, path, potential)
        report.update(top=labels[path[0]], bottom=labels[path[-1]], rows=rows,
                      outside_centers=sorted(potential.difference(path[1:-1])),
                      indexed_groups=any("[" in label for label in labels.values()))
    _draw(mol, report, numbering)
    return report
