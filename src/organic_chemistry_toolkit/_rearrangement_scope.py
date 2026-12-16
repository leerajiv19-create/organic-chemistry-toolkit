"""Additional one-step candidates for guided rearrangement sequences."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions


# The two aryl aldehyde paths differ in which bond migrates to oxygen.
# Keep the formate intact (no hydrolysis); hydride migration gives the acid.
# D2 excludes a separately represented isotopic H that would need remapping.
_ARYL_CHO = "[c;$(c1ccccc1):4]-[CH;D2:2]=[O:3]"
_EXTRA_REACTIONS = {
    "Baeyer-Villiger oxidation": (
        rdChemReactions.ReactionFromSmarts(_ARYL_CHO + ">>[c:4]O[CH:2]=[O:3]"),
        rdChemReactions.ReactionFromSmarts(_ARYL_CHO + ">>[c:4][CH0:2](=[O:3])O"),
    ),
    # Formal oxygen transfer across R2C=C=O gives a possible transient
    # alpha-lactone, not the product of subsequent opening and migration.
    "epoxidation": (
        rdChemReactions.ReactionFromSmarts(
            "[CX3;$(C(-[#6])-[#6]):1]=[CX2:2]=[O:3]>>[C:1]1O[C:2]1=[O:3]"
        ),
    ),
}


def _has_aryl_aldehyde(mol):
    """Ketone migratory scores cannot compare sites against aldehyde pathways."""
    reaction = _EXTRA_REACTIONS["Baeyer-Villiger oxidation"][0]
    return mol.HasSubstructMatch(reaction.GetReactantTemplate(0))


def _oxime_products(product, bond_geometries):
    """Retain unspecified replay and vary only the C=N just formed at map 1."""
    if Chem.SanitizeMol(product, catchErrors=True):
        yield product  # Count invalid products in the shared validator.
        return
    yield product
    carbon = next(a for a in product.GetAtoms() if a.HasProp("old_mapno")
                  and a.GetIntProp("old_mapno") == 1)
    bond = next(b for b in carbon.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
    if not any(info.type == Chem.StereoType.Bond_Double and info.centeredOn == bond.GetIdx()
               for info in Chem.FindPotentialStereo(product)):
        return
    ends = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    refs = [next(n.GetIdx() for n in product.GetAtomWithIdx(idx).GetNeighbors()
                 if n.GetIdx() not in ends) for idx in ends]
    yield from bond_geometries(product, bond, refs)
