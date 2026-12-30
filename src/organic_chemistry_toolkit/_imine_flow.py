"""Acid-catalyzed imine formation with a representative H3O+/H2O shuttle."""

from rdkit import Chem


def _chain(mol, heteroatom, *, allow_labeled_nitrogen=False):
    """Single saturated, unbranched alkyl chain apart from the reacting group."""
    return (mol is not None and len(Chem.GetMolFrags(mol)) == 1
            and not mol.GetRingInfo().NumRings()
            and sum(a.GetAtomicNum() == heteroatom for a in mol.GetAtoms()) == 1
            and all(a.GetAtomicNum() in (6, heteroatom) and a.GetDegree() <= 2
                    and not (a.GetFormalCharge() or a.GetNumRadicalElectrons())
                    and (not a.GetIsotope() or (allow_labeled_nitrogen and a.GetAtomicNum() == 7))
                    for a in mol.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
            == (1 if heteroatom == 8 else 0))


def _sites(m, partner):
    if (not _chain(partner, 7, allow_labeled_nitrogen=True)
            or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or m.GetRingInfo().NumRings()
            or any(a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] != [8]
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return
    hit = m.GetSubstructMatch(Chem.MolFromSmarts("[C]-[CX3]=O"))
    primary = partner.GetSubstructMatch(Chem.MolFromSmarts("[NH2]-[C]"))
    if hit and primary:
        return *hit, *primary


def _endpoint(m, partner, row):
    """Check both possible arrangements in local ligand order, independent of CIP."""
    sites = _sites(m, partner)
    if not sites:
        return None
    alpha, carbon, oxygen, amine, alkyl = sites
    invalid = None, "imine formation", "Imine products differ from the expected sites or geometry."
    if (row.sites != {1: (0, carbon), 3: (1, amine), 4: (1, alkyl)}
            or row.template != "imine formation" or len(row.products) != 1):
        return invalid
    g = Chem.RWMol(Chem.CombineMols(m, partner))
    nitrogen = m.GetNumAtoms() + amine
    g.RemoveBond(carbon, oxygen)
    g.GetAtomWithIdx(nitrogen).SetNumExplicitHs(0)
    g.AddBond(nitrogen, carbon, Chem.BondType.DOUBLE)
    g.RemoveAtom(oxygen)
    Chem.SanitizeMol(g)
    carbon -= int(oxygen < carbon)
    nitrogen -= 1
    alpha -= int(oxygen < alpha)
    for geometry in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
        candidate = Chem.Mol(g)
        bond = candidate.GetBondBetweenAtoms(nitrogen, carbon)
        bond.SetStereoAtoms(m.GetNumAtoms() + alkyl - 1, alpha)
        bond.SetStereo(geometry)
        Chem.SetDoubleBondNeighborDirections(candidate)
        Chem.AssignStereochemistry(candidate, cleanIt=True, force=True)
        if Chem.MolToSmiles(candidate) == row.products[0]:
            return candidate, "imine formation", "Checked C=N formation, alkyl groups and remote configurations."
    return invalid


def _imine_path(m, partner, row):
    """Replay one supplied E/Z candidate, without assigning a preference."""
    from .electron_flow import _transfer

    sites = _sites(m, partner)
    if not sites or row.template != "imine formation" or row.mechanism != "imine formation":
        raise ValueError("Replay requires an isolated aliphatic carbonyl and primary alkylamine.")
    alpha, carbon, oxygen, amine, alkyl = sites
    if (row.sites[1], row.sites[3], row.sites[4]) != ((0, carbon), (1, amine), (1, alkyl)):
        raise ValueError("Replay requires imine sites matching the reactants.")
    target, = row.products
    product = Chem.MolFromSmiles(target)
    geometry, = (b.GetStereo() for b in product.GetBonds()
                 if b.GetBondType() == Chem.BondType.DOUBLE)
    expected, _, note = _endpoint(m, partner, row)
    if expected is None:
        raise ValueError(note)
    reference = expected.GetBondBetweenAtoms(m.GetNumAtoms() + amine - 1, carbon - int(oxygen < carbon))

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
    label = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z"}.get(geometry, "corresponding")
    step(f"Water leaves as nitrogen forms the {label} iminium ion",
         (nitrogen, (nitrogen, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
    # The C=N geometry is established on dehydration, before loss of N–H.
    bond = state.GetBondBetweenAtoms(nitrogen, carbon)
    if reference.GetStereo() != Chem.BondStereo.STEREONONE:
        bond.SetStereoAtoms(*(i + int(i >= oxygen) for i in reference.GetStereoAtoms()))
        bond.SetStereo(reference.GetStereo())
    Chem.SetDoubleBondNeighborDirections(state)
    proton("Water deprotonates the iminium ion, regenerating hydronium", nitrogen, shuttle)
    if sorted(Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")) != sorted([target, "O", "[OH3+]"]):
        raise ValueError("Arrow products differ from the imine, water and regenerated hydronium.")
    return steps
