"""Thermal nitrile oxide capture by a single acyclic alkyne."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "nitrile oxide [3+2]"
_NAME = "isoxazole formation"
_DIPOLE = Chem.MolFromSmarts("[C;+0]#[N+]-[O-]")
_ALKYNE = Chem.MolFromSmarts("[C;+0]#!@[C;+0]")
_RING = rdChemReactions.ReactionFromSmarts(
    "[C:1]#[N+:2]-[O-:3].[C:4]#[C:5]>>[c:1]1[n+0:2][o+0:3][c:4][c:5]1")


def _register(add, partners):
    add(_KEY + "|nitrile oxide cycloaddition", _KEY,
        "A nitrile oxide adds across an alkyne in one concerted step to form an isoxazole.",
        "Enter the preformed dipole first and the alkyne as Partner. Thermal, uncatalyzed model.",
        "CC#[N+][O-]", _NAME)
    partners[_KEY] = "C#CC(=O)OC"


def _sites(m, partner):
    dipoles = m.GetSubstructMatches(_DIPOLE)
    pairs = partner.GetSubstructMatches(_ALKYNE)
    if len(dipoles) != 1 or len(pairs) != 1:
        return
    for mol in (m, partner):
        if (len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups()
                or any(a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in mol.GetAtoms())
                or sum(b.GetBondType() == Chem.BondType.TRIPLE for b in mol.GetBonds()) != 1
                or mol.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
            return
    if sum(abs(a.GetFormalCharge()) for mol in (m, partner) for a in mol.GetAtoms()) != 2:
        return
    for pair in (pairs[0], pairs[0][::-1]):
        yield {i: (int(i > 3), j) for i, j in enumerate((*dipoles[0], *pair), 1)}


def _flow(m, partner, sites):
    c, n, o, a, b = (slot * m.GetNumAtoms() + idx for slot, idx in sites.values())
    path = _Replay(Chem.CombineMols(m, partner), None)
    path.step("Concerted [3+2]: close both ends of the dipole and neutralize nitrogen",
              (o, (o, a), .35), ((a, b), (b, c), .35), ((c, n), n, .35))
    # Display the localized bond orders reached by the three arrows.
    for x, y, order in ((c, n, 2), (n, o, 1), (o, a, 1), (a, b, 2), (b, c, 1)):
        path.state.GetAtomWithIdx(x).SetIsAromatic(False)
        bond = path.state.GetBondBetweenAtoms(x, y)
        bond.SetIsAromatic(False)
        bond.SetBondType(Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
    return path


def _predict(m, partner, notes):
    rows = []
    seen = set()
    for sites in _sites(m, partner):
        path = _flow(m, partner, sites)
        product = Chem.MolToSmiles(Chem.RemoveHs(path.state))
        if product in seen:
            continue
        seen.add(product)
        changes = {"dipolar_capture": True, "net_inputs": "", "coproducts": (),
                   "formed_bonds": [(sites[3], sites[4]), (sites[1], sites[5])]}
        row = _row(product, _KEY, _NAME,
                   f"Dipole oxygen bonds to partner C[{sites[4][1]}]; the dipole carbon "
                   f"bonds to partner C[{sites[5][1]}].",
                   "The new five-membered ring is aromatic.", changes)
        row["sites"] = sites
        rows.append(row)
    notes.append("Thermal capture only; the competing orientations and dipole dimerization are "
                 "not ranked." if rows else "Require one nitrile oxide and one acyclic alkyne, without competing alkenes.")
    return rows


def _endpoint(m, partner, row):
    invalid = None, _KEY, "Incorrect dipole, partner orientation or bond edits."
    s = row.sites
    if (s not in _sites(m, partner) or row.template != _NAME or row.mechanism != _KEY
            or row.changes.get("formed_bonds") != [(s[3], s[4]), (s[1], s[5])]
            or row.changes.get("net_inputs") != "" or row.changes.get("coproducts") != ()):
        return invalid
    for graph, in _RING.RunReactants((m, partner)):
        if all(s[a.GetIntProp("old_mapno")][1] == a.GetIntProp("react_atom_idx")
               for a in graph.GetAtoms() if a.HasProp("old_mapno")):
            Chem.SanitizeMol(graph)
            return graph, _KEY, "Checked dipole and alkyne orientation against the isoxazole ring."
    return invalid


def _path(m, partner, row):
    target, _, note = _endpoint(m, partner, row)
    if target is None or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note)
    return _flow(m, partner, {i: row.sites[i] for i in range(1, 6)}).steps
