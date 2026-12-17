"""Qualitative chair comparisons for simple disubstituted cyclohexanes."""

from rdkit import Chem

from .chmc42 import _ring_face


def _group(atom, site):
    """Recognize simple groups; nearby alkyl preferences are too close to rank."""
    if atom.GetAtomicNum() == 8:
        return "OH" if atom.GetTotalNumHs(includeNeighbors=True) == 1 else None
    if atom.GetAtomicNum() != 6:
        return atom.GetSymbol()
    branches = [a for a in atom.GetNeighbors() if a.GetIdx() != site and a.GetAtomicNum() != 1]
    if any(a.GetAtomicNum() != 6 or a.GetTotalNumHs(includeNeighbors=True) != 3 for a in branches):
        return None
    return ("methyl", "ethyl", "isopropyl", "tert-butyl")[len(branches)]


def _chair_reasoning(mol) -> str | None:
    """Compare two ideal chairs using relative faces, never CIP or drawing order."""
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) != 1 or len(rings[0]) != 6 or len(Chem.GetMolFrags(mol)) != 1:
        return None
    ring = rings[0]
    if any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()):
        return None
    if any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
           or a.GetAtomicNum() not in (1, 6, 8, 9, 17, 35, 53)
           or (a.GetIdx() in ring and a.GetAtomicNum() != 6) for a in mol.GetAtoms()):
        return None

    sites = sorted((i, a.GetIdx()) for i in ring for a in mol.GetAtomWithIdx(i).GetNeighbors()
                   if a.GetIdx() not in ring and a.GetAtomicNum() != 1)
    if len(sites) != 2 or sites[0][0] == sites[1][0]:
        return None
    if any(a.GetIdx() in ring for group in mol.GetStereoGroups() for a in group.GetAtoms()):
        return None
    faces, names = [], []
    for i, x in sites:
        if mol.GetAtomWithIdx(i).GetChiralTag() not in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        ):
            return None
        name = _group(mol.GetAtomWithIdx(x), i)
        if not name:
            return None
        names.append(name)
        faces.append(_ring_face(mol, ring, i, x))

    (a, _), (b, _) = sites
    gap = abs(ring.index(a) - ring.index(b))
    distance = min(gap, 6 - gap)
    cis = faces[0] == faces[1]
    intro = (f"{'cis' if cis else 'trans'}-1,{distance + 1} cyclohexane substitution: "
             f"{names[0]} at C{a} and {names[1]} at C{b} are on "
             f"{'the same face' if cis else 'opposite faces'}. Axial bonds alternate up and down. "
             "A chair flip swaps axial and equatorial but preserves up and down. ")
    if cis == (distance == 2):
        return (intro + "Both groups can be equatorial (diequatorial) or both axial (diaxial). "
                "Sterics usually favor the diequatorial chair because it avoids 1,3-diaxial "
                "crowding. Other interactions can affect this qualitative prediction.")

    options = (f"C{a} axial and C{b} equatorial, or C{a} equatorial and C{b} axial. ")
    if names[0] == names[1]:
        return intro + options + "The identical groups exchange roles; the two chairs are equivalent."
    # Compare only well-separated steric penalties, not atom counts or masses.
    tiers = {"tert-butyl": 2, "isopropyl": 1, "ethyl": 1, "methyl": 1}
    ranks = [tiers.get(name, 0) for name in names]
    if ranks[0] == ranks[1]:
        return intro + options + "Both chairs have one axial group; no specific chair is ranked here."
    larger = ranks.index(max(ranks))
    return (intro + options + f"Sterics usually favor {names[larger]} at C{sites[larger][0]} "
            "equatorial to reduce 1,3-diaxial crowding. This is a qualitative estimate.")
