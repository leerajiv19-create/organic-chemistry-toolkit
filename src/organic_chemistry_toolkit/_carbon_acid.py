"""One formal deprotonation of a doubly activated methylene, before workup."""

from rdkit import Chem

from ._exam_workups import _row

_LABEL = "activated methylene deprotonation"
_GROUPS = {
    "nitrile": Chem.MolFromSmarts("C#N"),
    "ketone": Chem.MolFromSmarts("[CX3](=O)([CX4])[CX4]"),
    "ester": Chem.MolFromSmarts("[CX3](=O)O[CX4]"),
    "phosphonate": Chem.MolFromSmarts("P(=O)(O[CX4])(O[CX4])[CX4]"),
}


def _register(add):
    for key, alias in (("KH", "potassium hydride"), ("NaH", "sodium hydride")):
        add(f"{key}|{alias}", _LABEL,
            "Hydride accepts an acidic proton, releasing H2. Two adjacent electron-withdrawing "
            "groups stabilize the remaining anion. This is a base reaction, not hydride addition.",
            "One acyclic CH2 between two ketone, ester, nitrile or dialkyl phosphonate groups. "
            "Assumes dry ether or THF and no workup. Shows the carbon-centered contributor only.",
            "COC(=O)CC(=O)OC", _LABEL)


def _deprotonate(m, medium, notes):
    if medium not in {"", "thf", "drythf", "ether", "diethylether", "dryether"}:
        notes.append("Outside dry ether/THF scope. A protic solvent would consume hydride.")
        return []
    groups = [(name, hit) for name, query in _GROUPS.items() for hit in m.GetSubstructMatches(query)]
    if (len(groups) != 2 or len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   for a in m.GetAtoms())):
        return []
    # All heteroatoms and unsaturation must be explained by those two groups.
    visible = [i for _, hit in groups for i in hit if m.GetAtomWithIdx(i).GetAtomicNum() != 6]
    if (len(set(visible)) != len(visible)
            or set(visible) != {a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 6}
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return []
    left, right = (hit[0] for _, hit in groups)
    path = Chem.GetShortestPath(m, left, right)
    if len(path) != 3 or m.GetAtomWithIdx(path[1]).GetTotalNumHs() != 2:
        return []
    center = path[1]
    graph = Chem.RWMol(m)
    atom = graph.GetAtomWithIdx(center)
    atom.SetFormalCharge(-1)
    atom.SetNumExplicitHs(1)
    atom.SetNoImplicit(True)
    Chem.SanitizeMol(graph)
    reason = (f"C[{center}] has two stabilizing neighbors: {groups[0][0]} and {groups[1][0]}. "
              "The C–H electron pair stays on carbon as H2 forms. "
              "Other resonance drawings are not separate products.")
    notes.append(reason + " The metal counterion and H2 are included in arrow replay.")
    row = _row(Chem.MolToSmiles(graph), _LABEL, _LABEL, reason, "No new configuration assigned.",
               {"broken_bonds": [(center, "H")], "charge_change": -1})
    row["sites"] = {1: (0, center), 2: (0, left), 3: (0, right)}
    return [row]


def _path(m, key, row):
    from ._carbonyl_flow import _Replay

    metal = "[K+]" if key == "KH" else "[Na+]"
    ions = Chem.RWMol(Chem.MolFromSmiles(metal))
    hydride = Chem.Atom(1)
    hydride.SetFormalCharge(-1)
    hydride.SetNoImplicit(True)
    base = m.GetNumAtoms() + ions.AddAtom(hydride)
    Chem.SanitizeMol(ions)
    center = row.sites[1][1]
    path = _Replay(Chem.CombineMols(m, ions), [center])
    path.proton(f"Hydride removes H from C[{center}] and forms H2", center, base)
    if not path.matches(row.products[0], [metal, "[H][H]"]):
        raise ValueError("Expected anion, metal cation and hydrogen gas.")
    return path.steps
