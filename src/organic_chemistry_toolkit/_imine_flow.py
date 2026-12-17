"""Acid-catalyzed aldimine formation with a representative H3O+/H2O shuttle."""

from rdkit import Chem


def _chain(mol, heteroatom):
    """Single saturated, unbranched alkyl chain apart from the reacting group."""
    return (mol is not None and len(Chem.GetMolFrags(mol)) == 1
            and not mol.GetRingInfo().NumRings()
            and sum(a.GetAtomicNum() == heteroatom for a in mol.GetAtoms()) == 1
            and all(a.GetAtomicNum() in (6, heteroatom) and a.GetDegree() <= 2
                    and not (a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons())
                    for a in mol.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
            == (1 if heteroatom == 8 else 0))


def _imine_path(m, partner, row):
    """Replay one supplied E/Z candidate, without assigning a preference."""
    from .electron_flow import _transfer

    if (row.template != "imine formation" or row.mechanism != "imine formation"
            or not _chain(m, 8) or not _chain(partner, 7)):
        raise ValueError("Replay requires a straight-chain alkanal and primary alkylamine.")
    aldehyde = m.GetSubstructMatch(Chem.MolFromSmarts("[C]-[CH]=O"))
    primary = partner.GetSubstructMatch(Chem.MolFromSmarts("[NH2]-[C]"))
    if not aldehyde or not primary:
        raise ValueError("Replay requires an alkyl aldehyde and a primary amine.")
    alpha, carbon, oxygen = aldehyde
    amine, alkyl = primary
    if (row.sites[1], row.sites[3], row.sites[4]) != ((0, carbon), (1, amine), (1, alkyl)):
        raise ValueError("Imine sites do not match the reactants.")
    target, = row.products
    product = Chem.MolFromSmiles(target)
    geometry, = (b.GetStereo() for b in product.GetBonds()
                 if b.GetBondType() == Chem.BondType.DOUBLE)
    if geometry not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
        raise ValueError("Choose an explicit E or Z imine candidate.")

    nitrogen = m.GetNumAtoms() + amine
    shuttle = m.GetNumAtoms() + partner.GetNumAtoms()
    state = Chem.CombineMols(Chem.CombineMols(m, partner), Chem.MolFromSmiles("[OH3+]"))
    state = Chem.AddHs(state, onlyOnAtoms=[nitrogen, shuttle])
    for atom in state.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    state.UpdatePropertyCache()
    steps = []

    def step(title, *moves):
        nonlocal state
        result = _transfer(state, moves)
        steps.append((title, state, moves, result))
        state = result

    def proton(title, donor, base):
        h = next(n.GetIdx() for n in state.GetAtomWithIdx(donor).GetNeighbors()
                 if n.GetAtomicNum() == 1)
        step(title, (base, (base, h), 0.35), ((donor, h), donor, -0.35))

    # Bruice §16.8: addition precedes protonation of the tetrahedral alkoxide.
    step("Amine attacks the carbonyl; the pi pair moves to oxygen",
         (nitrogen, (nitrogen, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
    proton("Hydronium protonates the alkoxide", shuttle, oxygen)
    proton("Water deprotonates nitrogen to give the carbinolamine", nitrogen, shuttle)
    proton("Protonate the hydroxyl group to make water a leaving group", shuttle, oxygen)
    label = "E" if geometry == Chem.BondStereo.STEREOE else "Z"
    step(f"Water leaves as nitrogen forms the {label} iminium ion",
         (nitrogen, (nitrogen, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
    # The C=N geometry is established on dehydration, before loss of N–H.
    bond = state.GetBondBetweenAtoms(nitrogen, carbon)
    bond.SetStereoAtoms(m.GetNumAtoms() + alkyl, alpha)
    bond.SetStereo(geometry)
    Chem.SetDoubleBondNeighborDirections(state)
    proton("Water deprotonates the iminium ion, regenerating hydronium", nitrogen, shuttle)
    if sorted(Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")) != sorted([target, "O", "[OH3+]"]):
        raise ValueError("Arrow products differ from the imine, water and regenerated hydronium.")
    return steps
