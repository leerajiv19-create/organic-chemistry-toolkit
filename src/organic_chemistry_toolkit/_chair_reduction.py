"""Relative faces of 4-alkylcyclohexanones, including symmetry-related ring paths."""

from rdkit import Chem

from .chmc42 import _ring_face


def _chair_sites(m, *, relative_only=False):
    # Without a second substituent the two paths from C4 to the carbonyl
    # are equivalent. C4 alone cannot carry an absolute configuration.
    match = m.GetSubstructMatch(Chem.MolFromSmarts("O=C1[CH2][CH2][CH]([C])[CH2][CH2]1"))
    if (not match or m.GetRingInfo().NumRings() != 1 or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   for a in m.GetAtoms())):
        return None
    oxygen, carbon, a, b, anchor, side, c, d = match
    if relative_only:
        # A functionalized side chain still defines the opposite ring face,
        # but it need not lock the chair or justify any preference.
        return (carbon, a, b, anchor, c, d), oxygen, side, False
    branch = [atom for atom in m.GetAtoms() if not atom.IsInRing() and atom.GetIdx() != oxygen]
    if any(atom.GetAtomicNum() != 6 or atom.GetHybridization() != Chem.HybridizationType.SP3
           for atom in branch):
        return None
    locked = len(branch) == 4 and m.GetAtomWithIdx(side).GetDegree() == 4
    if not locked and any(atom.GetDegree() > 2 for atom in branch):
        return None
    return (carbon, a, b, anchor, c, d), oxygen, side, locked


def _orient_chair(product, sites, trans):
    ring, oxygen, side, _ = sites
    carbon, anchor = ring[0], ring[3]
    # Either common reference direction gives the same isomer. Recompute
    # relative parity in the actual ligand order (explicit H in the ledger).
    for i in (carbon, anchor):
        product.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    opposite = _ring_face(product, ring, carbon, oxygen) != _ring_face(product, ring, anchor, side)
    if opposite != trans:
        product.GetAtomWithIdx(carbon).InvertChirality()


def _trans_alcohol(smiles):
    product = Chem.MolFromSmiles(smiles)
    oxygen, carbon, a, b, anchor, side, c, d = product.GetSubstructMatch(
        Chem.MolFromSmarts("[OH][CH]1[CH2][CH2][CH]([C])[CH2][CH2]1"))
    ring = (carbon, a, b, anchor, c, d)
    return _ring_face(product, ring, carbon, oxygen) != _ring_face(product, ring, anchor, side)


def _chair_candidates(m, candidate, medium, temperature, notes, *, compare_relative=False):
    sites = _chair_sites(m)
    if not sites and compare_relative:
        sites = _chair_sites(m, relative_only=True)
    if not sites or candidate["sites"].get(2) != (0, sites[0][0]):
        return []
    ring, oxygen, _, locked = sites
    rank = locked and medium in {"", "meoh", "methanol", "ethanol", "etoh"} and temperature is None
    notes.append("Relative cis/trans faces: the equivalent ring paths preclude a simple Re/Si label. "
                 "Compare the chair with the C4 substituent equatorial.")
    notes.append("With equatorial tert-butyl anchoring the chair, small hydride often approaches "
                 "axially to reduce torsional strain. This qualitative bias assumes ordinary alcoholic "
                 "conditions; no ratio is inferred." if rank else
                 "Chair populations and approach energies are unresolved; both products are unranked.")
    variants = []
    for trans in (True, False):
        product = Chem.Mol(m)
        product.GetBondBetweenAtoms(ring[0], oxygen).SetBondType(Chem.BondType.SINGLE)
        Chem.SanitizeMol(product)
        _orient_chair(product, sites, trans)
        stereo = ("trans-1,4: axial hydride approach gives equatorial OH." if trans else
                  "cis-1,4: equatorial hydride approach gives axial OH.")
        variants.append(dict(candidate, products=(Chem.MolToSmiles(product),), stereo=stereo,
                             within=int(rank and trans), selectivity=notes[-1]))
    return variants
