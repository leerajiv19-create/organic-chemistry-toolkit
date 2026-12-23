"""Intramolecular condensation of a free primary amine and a tethered carbonyl."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._polar_flow import _close_imine

_KEY = "cyclic imine (catalytic acid)"
_NAME = "intramolecular primary amine condensation"
_NET = rdChemReactions.ReactionFromSmarts("([NH2:1].[CX3:2]=[O:3])>>([NH0:1]=[C:2]).[OH2:3]")
_EVIDENCE = ("Assuming a dilute solution, catalytic acid and water removal, a short tether "
             "favors five- or six-membered ring closure over intermolecular condensation. "
             "Report the neutral imine after isolation.")


def _register(add):
    add(_KEY, _NAME, "The amine attacks its own carbonyl. Loss of water gives a cyclic imine.",
        "One primary amino aldehyde or ketone; five- or six-membered ring. Excess acid "
        "protonates the amine; water favors reversal.", "NCCCC=O", _NAME)


def _site(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() or m.GetStereoGroups()
            or sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6) != [7, 8]
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum() or a.GetIsotope()
                   for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return
    amine = m.GetSubstructMatch(Chem.MolFromSmarts("[NH2]-[CH2]"))
    carbonyl = m.GetSubstructMatch(Chem.MolFromSmarts("[CX3]=O"))
    if not amine or not carbonyl:
        return
    n, c = amine[0], carbonyl[0]
    size = len(Chem.GetShortestPath(m, n, c))
    if size in (5, 6) and all(a.GetDegree() < 4 for a in m.GetAtomWithIdx(c).GetNeighbors()):
        return n, c, carbonyl[1], size


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if (not site or medium not in {"", "benzene", "toluene", "dcm", "ch2cl2"}
            or temperature is not None and not 0 <= temperature <= 120):
        notes.append("Require a free primary amino carbonyl, short tether and nonaqueous conditions.")
        return []
    n, c, o, size = site
    graph = Chem.RWMol(m)
    graph.GetAtomWithIdx(n).SetNumExplicitHs(0)
    graph.AddBond(n, c, Chem.BondType.DOUBLE)
    graph.RemoveAtom(o)
    Chem.SanitizeMol(graph)
    row = _row(Chem.MolToSmiles(graph), _NAME, _NAME, f"Close a {size}-membered ring via a carbinolamine.",
               "Retain existing stereocenters. The imine carbon is planar.",
               {"imine_ring": size, "net_inputs": "[OH3+]", "coproducts": ("O", "[OH3+]")})
    row["sites"] = {i: (0, atom) for i, atom in enumerate((n, c, o), 1)}
    notes.append("Hydronium represents a proton shuttle. Excess acid or bulk water can suppress condensation.")
    return [row]


def _endpoint(m, row):
    site = _site(m)
    if (site and row.sites == {i: (0, a) for i, a in enumerate(site[:3], 1)}
            and row.changes.get("imine_ring") == site[3] and row.changes.get("net_inputs") == "[OH3+]"
            and row.changes.get("coproducts") == ("O", "[OH3+]")):
        for graph, water in _NET.RunReactants((m,)):
            Chem.SanitizeMol(graph)
            if graph.GetRingInfo().NumRings() == 1 and Chem.MolToSmiles(water) == "O":
                return graph, _NAME, "Checked C=N closure, water loss and catalyst return."
    return None, "", "Incorrect tether, carbonyl or proton inventory."


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note)
    n, c, o, size = _site(m)
    acid = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[OH3+]")), [n, acid])
    _close_imine(path, acid, o, n, c, size)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Imine, water or regenerated acid missing.")
    return path.steps
