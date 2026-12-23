"""Preserve alkene reference positions across Baeyer–Villiger oxygen insertion/removal."""

from rdkit import Chem


_VINYL_KETONE = Chem.MolFromSmarts("[#6]-C(=O)-C=C")


def _run_bv(rule, substrate, limit):
    # RDKit cannot follow a stereo reference across a broken single bond.
    # The migration preserves the two sides of C=C, not necessarily its CIP label.
    assigned = [b for b in substrate.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
                and len(b.GetStereoAtoms()) == 2
                and b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 6]
    if not assigned:
        return rule.RunReactants((substrate,), maxProducts=limit)
    copy = Chem.Mol(substrate)
    for bond in assigned:
        copy.GetBondWithIdx(bond.GetIdx()).SetStereo(Chem.BondStereo.STEREONONE)
    outcomes = rule.RunReactants((copy,), maxProducts=limit)
    for product, in outcomes:
        origins = {a.GetIntProp("react_atom_idx"): a.GetIdx() for a in product.GetAtoms()
                   if a.HasProp("react_atom_idx")}
        for source in assigned:
            ends = source.GetBeginAtomIdx(), source.GetEndAtomIdx()
            if not all(i in origins for i in ends):
                continue
            target = product.GetBondBetweenAtoms(*(origins[i] for i in ends))
            refs = []
            for end, old in zip(ends, source.GetStereoAtoms()):
                new = origins.get(old)
                if new is None or not product.GetBondBetweenAtoms(origins[end], new):
                    # The inserted O (or the restored carbonyl C in reverse)
                    # is the only neighbor absent from the original adjacency.
                    previous = {origins.get(a.GetIdx()) for a in substrate.GetAtomWithIdx(end).GetNeighbors()}
                    new, = [a.GetIdx() for a in product.GetAtomWithIdx(origins[end]).GetNeighbors()
                            if a.GetIdx() not in previous]
                refs.append(new)
            if target.GetBeginAtomIdx() != origins[ends[0]]:
                refs.reverse()
            target.SetStereoAtoms(*refs)
            target.SetStereo(source.GetStereo())
        Chem.SetDoubleBondNeighborDirections(product)
    return outcomes
