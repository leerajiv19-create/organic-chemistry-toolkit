"""Conditional ring substitution and acid-driven rearomatization."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_BROMINE = "Br2/heat (pyridine ring)"
_DIENONE = "dienone-phenol rearrangement"
_RING = Chem.MolFromSmarts("n1ccccc1")
_PATTERN = "[O:1]=[C:2]1[CH:3]=[CH:4][C:5]([CX4:6])([CX4:7])[CH:8]=[CH:9]1"
_DIENE = Chem.MolFromSmarts(_PATTERN)
_SHIFT = rdChemReactions.ReactionFromSmarts(
    _PATTERN + ">>[OH:1][c:2]1[cH:3][c:4]([C:6])[c:5]([C:7])[cH:8][cH:9]1")


def _register(add):
    add(_BROMINE, "ring bromination", "Compare ring substitution sites. Attack beta to nitrogen "
        "avoids a resonance contributor with positive charge on the ring nitrogen.",
        "Pyridine or alkylpyridine. Forcing conditions assumed. Ring isomers only; radical side-chain "
        "bromination and binding to nitrogen can compete.", "CCc1ccccn1", "pyridine ring bromination")
    add(_DIENONE, "acidic migration", "Acid activates the carbonyl. A 1,2 shift followed by proton "
        "loss restores aromaticity and gives a phenol.",
        "Isolated 4,4-dialkylcyclohexa-2,5-dienones only. Compare both migrations; no rate inferred.",
        "O=C1C=CC(C)(CC)C=C1", _DIENONE)


def _predict(m, key, temperature, notes):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() != 1
            or any(a.GetAtomMapNum() or a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or (not a.IsInRing() and (a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3)
                       and not (key == _DIENONE and a.GetAtomicNum() == 8)) for a in m.GetAtoms())):
        return []
    rows = {}
    if key == _DIENONE:
        if not m.HasSubstructMatch(_DIENE) or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1:
            return []
        for product, in _SHIFT.RunReactants((m,)):
            Chem.SanitizeMol(product)
            s = Chem.MolToSmiles(product)
            sites = {a.GetIntProp("old_mapno"): (0, a.GetIntProp("react_atom_idx"))
                     for a in product.GetAtoms() if a.HasProp("old_mapno")}
            row = _row(s, key, key, f"Group at C[{sites[6][1]}] migrates to C[{sites[4][1]}]. "
                       "Restoring aromaticity favors rearrangement.", "No new tetrahedral configuration.",
                       {"dienone": True, "net_inputs": "[OH3+]", "coproducts": ("[OH3+]",)})
            row["sites"] = sites
            rows.setdefault(s, row)
        return list(rows.values())
    ring = m.GetSubstructMatch(_RING)
    if not ring or (temperature is not None and temperature <= 25):
        return []
    notes.append("Conditional comparison among ring products only. Pyridines resist electrophilic "
                 "attack. Heat alone does not exclude side-chain bromination.")
    for i, site in enumerate(ring):
        atom = m.GetAtomWithIdx(site)
        if not i or not atom.GetTotalNumHs():
            continue
        graph = Chem.RWMol(m)
        graph.AddBond(site, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        s = Chem.MolToSmiles(graph)
        crowded = sum(n.GetDegree() == 3 for n in atom.GetNeighbors())
        beta = i in (2, 4)
        row = _row(s, "ring bromination", "pyridine ring bromination",
                   ("Beta to nitrogen. " if beta else "A less stable sigma complex is expected. ")
                   + f"Adjacent alkyl groups: {crowded}.", "No new stereocenter.",
                   {"pyridine_site": site, "net_inputs": "BrBr", "coproducts": ("Br",)})
        row["sites"] = {1: (0, site)}
        row["within"] = 3 - crowded if beta else 0
        rows.setdefault(s, row)
    return list(rows.values())


def _endpoint(m, row, key):
    graph = Chem.RWMol(m)
    invalid = None, "", "Incorrect ring site."
    if key == _BROMINE:
        site = row.changes.get("pyridine_site")
        if (site not in m.GetSubstructMatch(_RING)[1:] or row.sites.get(1) != (0, site)
                or not m.GetAtomWithIdx(site).GetTotalNumHs()):
            return invalid
        graph.AddBond(site, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
        kind = "ring bromination"
    else:
        hit = tuple(row.sites[i][1] for i in range(1, 10))
        if hit not in m.GetSubstructMatches(_DIENE, uniquify=False):
            return invalid
        o, c, a, b, d, group, *_ = hit
        graph.RemoveBond(d, group)
        graph.AddBond(b, group, Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(o, c).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(c, a).SetBondType(Chem.BondType.DOUBLE)
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(b, d).SetBondType(Chem.BondType.DOUBLE)
        kind = key
    Chem.SanitizeMol(graph)
    return graph, kind, "Checked ring substitution pattern and retention of the side chains."
