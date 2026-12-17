"""Net products for simple isotope workups and aqueous oxymercuration."""

from itertools import product

from rdkit import Chem


_WORKUPS = {
    "BD3": {"", "thf", "drythf"},
    "Hg(OAc)2 then NaBH4": {"", "thf", "aqueousthf", "water", "aqueous", "h2o", "thf/h2o", "h2o/thf"},
    "D2O": {"", "ether", "diethylether", "thf", "d2o", "drythf", "dryether"},
}


def _row(smiles, mechanism, template, selectivity, stereo, changes):
    return dict(products=(smiles,), mechanism=mechanism, template=template,
                selectivity=selectivity, stereo=stereo, changes=changes, sites={},
                geometry_options=(), hydride_face=None, priority=0, within=0)


def _deuterium():
    atom = Chem.Atom(1)
    atom.SetIsotope(2)
    return atom


def _quench(mol):
    site = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH2,CH3]-[Mg;D2]-[Cl,Br,I;D1]"))
    if (not site or any(a.GetAtomicNum() != 6 and a.GetIdx() not in site[1:] for a in mol.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())):
        return []
    carbon, mg, halogen = site
    result = Chem.RWMol(mol)
    result.ReplaceAtom(mg, _deuterium())
    result.RemoveAtom(halogen)
    Chem.SanitizeMol(result)
    return [_row(Chem.MolToSmiles(result), "Grignard deuterolysis", "Grignard D2O quench",
                 f"Deuterium goes to C[{carbon}], the original organomagnesium site.",
                 "No stereocenter forms at the methyl or primary carbon.",
                 {"broken_bonds": [(carbon, mg)], "formed_bonds": [(carbon, "D")]})]


def _alcohols(mol, oh, other, labeled):
    from .planning import _stereospecific_alkene_addition

    # Distinguish pre-existing H from incoming D in the shared syn face model.
    source = Chem.AddHs(mol, onlyOnAtoms=[other]) if labeled else mol
    result = Chem.RWMol(source)
    bond = result.GetBondBetweenAtoms(oh, other)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    bond.SetBondType(Chem.BondType.SINGLE)
    for b in result.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    result.AddBond(oh, result.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    if labeled:
        for i in range(source.GetNumAtoms()):
            result.GetAtomWithIdx(i).SetIntProp("react_atom_idx", i)
        result.GetAtomWithIdx(oh).SetIntProp("old_mapno", 1)
        result.GetAtomWithIdx(other).SetIntProp("old_mapno", 2)
        result.AddBond(other, result.AddAtom(_deuterium()), Chem.BondType.SINGLE)
        variants = _stereospecific_alkene_addition(source, result, atomic_num=(8, 1), anti=False)
        for variant in variants:
            yield Chem.MolToSmiles(Chem.RemoveHs(variant))
        return

    # Demercuration is not stereospecific. Vary only newly created centers.
    result.GetAtomWithIdx(other).SetNoImplicit(False)
    Chem.SanitizeMol(result)
    centers = [s.centeredOn for s in Chem.FindPotentialStereo(result)
               if s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn in (oh, other)]
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    for assignment in product(tags, repeat=len(centers)):
        for i, tag in zip(centers, assignment):
            result.GetAtomWithIdx(i).SetChiralTag(tag)
        yield Chem.MolToSmiles(result)


def _workup_rows(key, mol, medium, notes):
    if medium not in _WORKUPS[key]:
        notes.append("Incompatible medium for this workup profile.")
        return []
    if len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return []
    if key == "D2O":
        return _quench(mol)
    rings = mol.GetRingInfo().AtomRings()
    multiple = [b for b in mol.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if (any(a.GetAtomicNum() != 6 for a in mol.GetAtoms())
            or len(multiple) != 1 or multiple[0].GetBondType() != Chem.BondType.DOUBLE
            or len(rings) > 1 or any(not 5 <= len(r) <= 7 for r in rings)):
        return []
    labeled = key == "BD3"
    if labeled and any(s.type == Chem.StereoType.Bond_Double and s.specified != Chem.StereoSpecified.Specified
                       for s in Chem.FindPotentialStereo(mol)):
        notes.append("Specify alkene geometry to determine the syn products.")
        return []
    ends = sorted((multiple[0].GetBeginAtom(), multiple[0].GetEndAtom()),
                  key=lambda a: a.GetDegree(), reverse=not labeled)
    a, b = (atom.GetIdx() for atom in ends)
    sites = [(a, b)]
    if ends[0].GetDegree() == ends[1].GetDegree():
        sites.append((b, a))
        reason = "Equal substitution: consider either OH site without ranking."
    else:
        reason = "OH at the less substituted carbon." if labeled else "OH at the more substituted carbon."
    rows = {}
    for oh, other in sites:
        for smiles in _alcohols(mol, oh, other, labeled):
            rows[smiles] = _row(
                smiles, "deuteroboration–oxidation" if labeled else "oxymercuration–demercuration",
                "alkene hydration with BD3 oxidation" if labeled else "alkene hydration with oxymercuration",
                reason, "Syn D and OH; both faces." if labeled else "No fixed overall syn/anti relationship.",
                {"bond_order_changes": [(oh, other, 2, 1)],
                 "formed_bonds": [(oh, "O"), (other, "D" if labeled else "H")]})
    return [rows[s] for s in sorted(rows)]
