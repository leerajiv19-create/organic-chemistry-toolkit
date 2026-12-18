"""Full-conversion template candidates for two endocyclic alkene sites."""

from rdkit import Chem


def _complete(m, name):
    """Return complete product groups only; () leaves ordinary template matches alone."""
    if name not in ("reductive ozonolysis", "dihydroxylation"):
        return ()
    rings = m.GetRingInfo().AtomRings()
    # In a single small ring both alkene geometries follow from the ring paths.
    if (len(rings) != 1 or len(rings[0]) not in (5, 6, 7) or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in m.GetAtoms())):
        return ()
    bonds = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if len(bonds) != 2 or any(not b.IsInRing() or b.GetBondType() != Chem.BondType.DOUBLE
                              for b in bonds):
        return ()
    sites = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in bonds]
    ends = [i for pair in sites for i in pair]
    if len(set(ends)) != 4 or any(m.GetAtomWithIdx(i).HasProp("_protected") for i in ends):
        return ()

    graph = Chem.RWMol(m)
    for atom in graph.GetAtoms():
        atom.SetIntProp("react_idx", 0)
        atom.SetIntProp("react_atom_idx", atom.GetIdx())
        atom.ClearProp("old_mapno")
    cleave = name == "reductive ozonolysis"
    for a, b in sites:
        if cleave:
            graph.RemoveBond(a, b)
        else:
            bond = graph.GetBondBetweenAtoms(a, b)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondType(Chem.BondType.SINGLE)
    for slot, i in enumerate(ends, 1):
        graph.GetAtomWithIdx(i).SetIntProp("old_mapno", slot)
        graph.AddBond(i, graph.AddAtom(Chem.Atom(8)),
                      Chem.BondType.DOUBLE if cleave else Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    if cleave:
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        # The fragments belong to one event, even when chemically identical.
        return (Chem.GetMolFrags(graph, asMols=True),)

    from .planning import _stereospecific_alkene_addition

    # The shared face model reads slots 1 and 2. Apply the second pair first
    # so the final pass restores the original four slots for the trace.
    variants = (graph,)
    for order in (ends[2:] + ends[:2], ends):
        following = []
        for start in variants:
            for slot, i in enumerate(order, 1):
                start.GetAtomWithIdx(i).SetIntProp("old_mapno", slot)
            following.extend(_stereospecific_alkene_addition(m, start, atomic_num=8, anti=False))
        variants = following
    unique = {Chem.MolToSmiles(p): (p,) for p in variants}
    return tuple(unique.values())
