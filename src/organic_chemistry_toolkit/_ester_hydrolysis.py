"""Complete saponification of simple esters, before any acid workup."""

from rdkit import Chem


# Formates, saturated acyl groups and aroyl groups; methyl, primary or
# secondary alkoxy groups. Exclude acylals (two oxygens on the same carbon).
_ESTER = Chem.MolFromSmarts(
    "[CX3;H1,$(C-[CX4,c])](=[O;D1])-[O;D2]-[CX4;!H0;!$(C(-O)-O)]"
)


def _saponify(mol: Chem.Mol) -> tuple[str, ...]:
    """Return all fragments with multiplicity, or abstain on unsupported substrates."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return ()
    sites = mol.GetSubstructMatches(_ESTER)
    if not sites:
        return ()

    # Require every heteroatom to belong to a supported ester. Never return
    # partial conversion of a mixed substrate or guess about competing groups.
    oxygens = {idx for _, oxo, alkoxy, _ in sites for idx in (oxo, alkoxy)}
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() or atom.GetNumRadicalElectrons():
            return ()
        if atom.GetAtomicNum() not in (1, 6) and atom.GetIdx() not in oxygens:
            return ()

    products = Chem.RWMol(mol)
    for acyl, _, alkoxy, _ in sites:
        products.RemoveBond(acyl, alkoxy)
        products.GetAtomWithIdx(alkoxy).SetNumExplicitHs(1)
        oxygen = Chem.Atom(8)
        oxygen.SetFormalCharge(-1)
        products.AddBond(acyl, products.AddAtom(oxygen), Chem.BondType.SINGLE)
        sodium = Chem.Atom(11)
        sodium.SetFormalCharge(1)
        products.AddAtom(sodium)

    Chem.SanitizeMol(products)
    Chem.AssignStereochemistry(products, cleanIt=True, force=True)
    return tuple(sorted(Chem.MolToSmiles(products, isomericSmiles=True).split(".")))
