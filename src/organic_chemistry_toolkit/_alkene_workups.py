"""Net alkene workups requiring more than a single registry match."""

from rdkit import Chem

from ._exam_workups import _WORKUPS, _alcohols, _deuterium, _row
from .planning import _stereospecific_alkene_addition


def _hydrocarbon(m):
    return (len(Chem.GetMolFrags(m)) == 1
            and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge()
                    and not a.GetIsotope() and not a.GetNumRadicalElectrons() for a in m.GetAtoms())
            and not any(b.GetBondType() == Chem.BondType.TRIPLE for b in m.GetBonds()))


def _deuterate(m, notes):
    bonds = m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
    if len(bonds) != 1 or not _hydrocarbon(m):
        return []
    ends = bonds[0]
    bond = m.GetBondBetweenAtoms(*ends)
    if bond.IsInRing() and not any(bond.IsInRingSize(i) for i in (5, 6, 7)):
        return []
    if any(s.type == Chem.StereoType.Bond_Double and s.specified != Chem.StereoSpecified.Specified
           for s in Chem.FindPotentialStereo(m)):
        notes.append("Specify E/Z geometry to determine the syn products.")
        return []
    # Expose the original H atoms so the face calculation can distinguish
    # each incoming D from a hydrogen already attached to its alkene carbon.
    source = Chem.AddHs(m, onlyOnAtoms=list(ends))
    result = Chem.RWMol(source)
    for atom in result.GetAtoms():
        atom.SetIntProp("react_atom_idx", atom.GetIdx())
    for b in result.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    reduced = result.GetBondBetweenAtoms(*ends)
    reduced.SetStereo(Chem.BondStereo.STEREONONE)
    reduced.SetBondType(Chem.BondType.SINGLE)
    for number, i in enumerate(ends, 1):
        result.GetAtomWithIdx(i).SetIntProp("old_mapno", number)
        result.AddBond(i, result.AddAtom(_deuterium()), Chem.BondType.SINGLE)
    variants = _stereospecific_alkene_addition(source, result, atomic_num=1, anti=False)
    products = sorted({Chem.MolToSmiles(Chem.RemoveHs(p)) for p in variants})
    return [_row(s, "surface addition", "alkene deuteration",
                 "One D is delivered to each alkene carbon.", "Syn delivery; no face preference.",
                 {"bond_order_changes": [(*ends, 2, 1)], "formed_bonds": [(i, "D") for i in ends]})
            for s in products]


def _aryl_alkene(m):
    bonds = m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
    if (len(bonds) == 1 and _hydrocarbon(m) and not m.GetBondBetweenAtoms(*bonds[0]).IsInRing()
            and any(n.GetIsAromatic() for i in bonds[0] for n in m.GetAtomWithIdx(i).GetNeighbors())):
        return bonds[0]


def _aryl_hydration(m, medium):
    ends = _aryl_alkene(m)
    if not ends or medium not in _WORKUPS["Hg(OAc)2 then NaBH4"]:
        return []
    rows = {}
    for oh, other in (ends, ends[::-1]):
        if m.GetAtomWithIdx(oh).GetDegree() < m.GetAtomWithIdx(other).GetDegree():
            continue
        for s in _alcohols(m, oh, other, False):
            rows[s] = _row(s, "oxymercuration–demercuration", "alkene hydration with oxymercuration",
                           "Model the more substituted OH site; retain either site at equal substitution.",
                           "Demercuration does not enforce an overall anti relationship.",
                           {"bond_order_changes": [(oh, other, 2, 1)],
                            "formed_bonds": [(oh, "O"), (other, "H")]})
    return [rows[s] for s in sorted(rows)]


def _permanganate(m, notes):
    """Count original vinylic hydrogens before cutting any bonds."""
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
    if not sites:
        return []
    ends = [i for pair in sites for i in pair]
    if (len(sites) > 4 or len(set(ends)) != len(ends) or not _hydrocarbon(m)
            or any(a.GetAtomMapNum() for a in m.GetAtoms())):
        notes.append("Cleavage requires one to four noncumulated C=C bonds in a single hydrocarbon.")
        return []
    edited = Chem.RWMol(m)
    for a, b in sites:
        edited.RemoveBond(a, b)
    outcomes = {}
    for i in ends:
        h = m.GetAtomWithIdx(i).GetTotalNumHs()
        atom = edited.GetAtomWithIdx(i)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(True)
        edited.AddBond(i, edited.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        if h:
            order = Chem.BondType.SINGLE if h == 1 else Chem.BondType.DOUBLE
            edited.AddBond(i, edited.AddAtom(Chem.Atom(8)), order)
        outcomes[i] = ("ketone", "carboxylic acid", "carbon dioxide")[h]
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    products = tuple(sorted(Chem.MolToSmiles(p) for p in Chem.GetMolFrags(edited, asMols=True)))
    row = _row(products[0], "oxidative cleavage", "hot permanganate cleavage",
               "Count H on each alkene carbon: none gives a ketone, one an acid, two CO2.",
               "Cleavage removes alkene geometry. Assumes no epimerization elsewhere.",
               {"broken_bonds": list(sites), "oxidation_products": outcomes})
    row["products"] = products
    row["sites"] = {n: (0, i) for n, i in enumerate(ends, 1)}
    notes.append("Assumes hot concentrated oxidant and acidic workup. CO2 is included. "
                 "Further oxidation of fragments is not modeled.")
    return [row]


def _cleave_all(m, notes):
    """Return None for a conventional single-site event, [] if unsupported."""
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
    if len(sites) < 2:
        return None
    ends = [i for pair in sites for i in pair]
    if len(set(ends)) != len(ends) or not _hydrocarbon(m):
        notes.append("Exhaustive cleavage requires distinct, noncumulated hydrocarbon alkene sites.")
        return []
    result = Chem.RWMol(m)
    for a, b in sites:
        result.RemoveBond(a, b)
    for i in ends:
        result.AddBond(i, result.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    Chem.SanitizeMol(result)
    products = tuple(sorted(Chem.MolToSmiles(p) for p in Chem.GetMolFrags(result, asMols=True)))
    row = _row(products[0], "reductive ozonolysis", "reductive ozonolysis",
               f"All {len(sites)} C=C sites cleave under excess ozone and reductive workup.",
               "The original alkene geometries are lost.",
               {"broken_bonds": list(sites), "formed_bonds": [(i, "=O") for i in ends]})
    row["products"] = products
    return [row]
