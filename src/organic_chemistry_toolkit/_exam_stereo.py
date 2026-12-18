"""Local stereochemical consequences of mapped addition and elimination events."""

from itertools import combinations, product

from rdkit import Chem

_TAGS = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def _radical_faces(mol, source, result, indices):
    if (not source.IsInRing() or source.GetBondType() != Chem.BondType.DOUBLE
            or mol.GetRingInfo().NumRings() != 1
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   for a in mol.GetAtoms())):
        return []
    centers = [s.centeredOn for s in Chem.FindPotentialStereo(result)
               if s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn in indices
               and s.specified == Chem.StereoSpecified.Unspecified]
    if not centers:
        return []
    # Br attack and H abstraction are separate events, with no syn/anti constraint.
    variants = set()
    for tags in product(_TAGS, repeat=len(centers)):
        for index, tag in zip(centers, tags):
            result.GetAtomWithIdx(index).SetChiralTag(tag)
        variants.add(Chem.MolToSmiles(result))
    return sorted(variants)


def _parity(atom, axis, lost, ref):
    """Normalize the tag to [other carbon, departing group, reference, fourth]."""
    order = [n.GetIdx() for n in atom.GetNeighbors()] + [None] * atom.GetTotalNumHs()
    positions = [order.index(i) for i in (axis, lost, ref)]
    positions.append(next(i for i in range(4) if i not in positions))
    swaps = sum(i > j for i, j in combinations(positions, 2))
    return (_TAGS.index(atom.GetChiralTag()) + swaps) % 2


def _anti_alkene(mol, sites, result, bond, origins):
    beta, alpha = (mol.GetAtomWithIdx(i) for i in sites)
    if (beta.GetTotalNumHs() != 1
            or any(a.IsInRing() or a.GetChiralTag() not in _TAGS for a in (beta, alpha))
            or not any(s.type == Chem.StereoType.Bond_Double and s.centeredOn == bond.GetIdx()
                       and s.specified == Chem.StereoSpecified.Unspecified
                       for s in Chem.FindPotentialStereo(result))):
        return []
    lost = [n.GetIdx() for n in alpha.GetNeighbors() if (0, n.GetIdx()) not in origins]
    if len(lost) != 1:
        return []
    refs = []
    parity = []
    for end in (bond.GetBeginAtom(), bond.GetEndAtom()):
        ref = next(n.GetIdx() for n in end.GetNeighbors()
                   if n.GetIdx() != bond.GetOtherAtomIdx(end.GetIdx()))
        refs.append(ref)
        if origins[end.GetIdx()][1] == sites[0]:
            parity.append(_parity(beta, sites[1], None, origins[ref][1]))
        else:
            parity.append(_parity(alpha, sites[0], lost[0], origins[ref][1]))
    # With H and leaving group anti, equal local parities place the two
    # retained references on the same side. Neither must be CIP-high.
    bond.SetStereoAtoms(*refs)
    bond.SetStereo(Chem.BondStereo.STEREOCIS if parity[0] == parity[1] else Chem.BondStereo.STEREOTRANS)
    Chem.SetDoubleBondNeighborDirections(result)
    return [Chem.MolToSmiles(result)]


def _template_e2(mol, result, sites):
    """Apply the anti constraint before canonicalization and route indexing."""
    beta, alpha = sites[1], sites[2]
    b, a = (mol.GetAtomWithIdx(i) for i in (beta, alpha))
    if b.GetTotalNumHs() != 1 or any(x.GetChiralTag() not in _TAGS for x in (a, b)):
        return True
    origins = [(0, atom.GetIntProp("react_atom_idx")) for atom in result.GetAtoms()]
    lost = [n.GetIdx() for n in a.GetNeighbors() if (0, n.GetIdx()) not in origins]
    if len(lost) != 1:
        return True
    if mol.GetBondBetweenAtoms(beta, alpha).IsInRingSize(6):
        from .chmc42 import _ring_face

        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) != 6 or beta not in ring or alpha not in ring or lost[0] in ring:
                continue
            other = [n.GetIdx() for n in b.GetNeighbors() if n.GetIdx() not in ring]
            if len(other) == 1:
                # Beta H is opposite the retained substituent. It can be
                # trans to X only if the retained substituent is cis to X.
                return _ring_face(mol, ring, beta, other[0]) == _ring_face(mol, ring, alpha, lost[0])
    if not (b.IsInRing() or a.IsInRing()):
        bond = result.GetBondBetweenAtoms(origins.index((0, beta)), origins.index((0, alpha)))
        if _anti_alkene(mol, (beta, alpha), result, bond, origins):
            result.SetBoolProp("_antiAssigned", True)
    return True


def _exam_variants(mol, key, rx, products, trace):
    """Return only local, unranked variants; an empty list defers to the caller."""
    radical = key == "HBr/ROOR" and rx == "anti-Markovnikov HBr addition"
    e2 = (key in {"KOtBu", "NaOtBu", "NaOEt", "NaOMe", "NaOPr", "NaOH"}
          and rx in {"dehydrohalogenation", "sulfonate elimination"})
    if not (radical or e2) or len(products) != 1 or len(Chem.GetMolFrags(mol)) != 1:
        return []
    mapped = trace.get("template_sites", {})
    groups = trace.get("product_origins")
    if not groups or any(i not in mapped or mapped[i] not in groups[0] for i in (1, 2)):
        return []
    origins = groups[0]
    sites = [mapped[i][1] for i in (1, 2)]
    indices = [origins.index(mapped[i]) for i in (1, 2)]
    result = Chem.MolFromSmiles(products[0])
    if result is None or result.GetNumAtoms() != len(origins):
        return []
    source = mol.GetBondBetweenAtoms(*sites)
    bond = result.GetBondBetweenAtoms(*indices)
    if not source or not bond:
        return []
    if radical and bond.GetBondType() == Chem.BondType.SINGLE:
        return _radical_faces(mol, source, result, indices)
    if e2 and source.GetBondType() == Chem.BondType.SINGLE and bond.GetBondType() == Chem.BondType.DOUBLE:
        return _anti_alkene(mol, sites, result, bond, origins)
    return []
