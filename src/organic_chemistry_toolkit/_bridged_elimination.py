"""Conditional alkene candidates for rigid 2-halonorbornanes."""

from rdkit import Chem


# Traverse the halogen-bearing two-carbon bridge first. The two bridgeheads
# must be consistent with one another in either orientation of the cage.
_CAGES = tuple(
    Chem.MolFromSmarts(f"[Cl,Br,I]-[CH]1-[CH2]-[C{far}H]2-[CH2]-[CH2]-[C{near}H]-1-[CH2]-2")
    for far, near in (("@", "@@"), ("@@", "@"))
)


def _cage_alignment(mol):
    """Measure X–C–C–H alignment in one minimized reactant, not a transition state."""
    if not _bridged_products(mol):
        return ""
    from rdkit.Chem import rdDistGeom, rdForceFieldHelpers, rdMolTransforms

    match = next(hit for query in _CAGES if (hit := mol.GetSubstructMatch(query, useChirality=True)))
    leaving, alpha, beta = match[:3]
    bridgehead = match[6]
    explicit = Chem.AddHs(mol)
    if (rdDistGeom.EmbedMolecule(explicit, randomSeed=123) != 0
            or not rdForceFieldHelpers.MMFFHasAllMoleculeParams(explicit)
            or rdForceFieldHelpers.MMFFOptimizeMolecule(explicit, maxIters=500) != 0):
        return ""
    conf = explicit.GetConformer()

    def angles(site):
        return sorted(abs(rdMolTransforms.GetDihedralDeg(conf, leaving, alpha, site, h.GetIdx()))
                      for h in explicit.GetAtomWithIdx(site).GetNeighbors() if h.GetAtomicNum() == 1)

    near, far = angles(beta)
    head, = angles(bridgehead)
    x = mol.GetAtomWithIdx(leaving).GetSymbol()
    return (f"One MMFF reactant conformer: absolute {x}[{leaving}]–C[{alpha}]–C[beta]–H "
            f"dihedrals are {near:.0f}° and {far:.0f}° at methylene C[{beta}], "
            f"and {head:.0f}° at bridgehead C[{bridgehead}]. Compare syn (0°) with anti (180°). "
            "These angles do not establish a transition state or a rate.")


def _bridged_products(mol: Chem.Mol) -> tuple[str, ...]:
    """Return the unranked, non-bridgehead alkene if direct HX loss occurs.

    The adjacent methylene has a nearly syn H for either leaving-group
    face. This is not evidence for ordinary anti E2 or a rate prediction.
    """
    if mol.GetNumAtoms() != 8 or mol.GetNumBonds() != 9 or mol.GetStereoGroups():
        return ()
    if any(a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ()
    for cage in _CAGES:
        match = mol.GetSubstructMatch(cage, useChirality=True)
        if not match:
            continue
        leaving, alpha, beta = match[:3]
        if mol.GetAtomWithIdx(alpha).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            return ()

        # The other beta site is a bridgehead (Bredt strain). Keep both
        # bridgehead configurations; only the halogen-bearing center is lost.
        product = Chem.RWMol(mol)
        product.GetAtomWithIdx(alpha).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        product.GetAtomWithIdx(beta).SetNumExplicitHs(1)
        product.GetBondBetweenAtoms(alpha, beta).SetBondType(Chem.BondType.DOUBLE)
        product.RemoveAtom(leaving)
        Chem.SanitizeMol(product)
        return (Chem.MolToSmiles(product),)
    return ()
