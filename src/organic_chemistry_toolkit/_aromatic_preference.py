"""Qualitative tie-breaking for simple substituted benzenes."""

from rdkit import Chem

_SIMPLE = Chem.MolFromSmarts("[c]-[Cl,Br,CH3,OH,$([N+](=O)[O-])]")


def _aryl_ester_para(mol):
    """Compare phenoxy and benzoyl rings before counting local directing votes."""
    rings = mol.GetRingInfo().AtomRings()
    link = mol.GetSubstructMatch(Chem.MolFromSmarts("c-O-C(=O)-c"))
    if (not link or len(rings) != 2 or len(Chem.GetMolFrags(mol)) != 1
            or any(len(r) != 6 for r in rings)
            or any(not mol.GetAtomWithIdx(i).GetIsAromatic() or mol.GetAtomWithIdx(i).GetAtomicNum() != 6
                   for r in rings for i in r)):
        return
    for ipso in (link[0], link[-1]):
        ring = next(r for r in rings if ipso in r)
        pos = ring.index(ipso)
        ortho = {ring[pos-1], ring[(pos+1) % 6]}
        substituents = [(i, a) for i in ring if i != ipso
                        for a in mol.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() not in ring]
        if any(i not in ortho or a.GetAtomicNum() != 6 or a.GetTotalNumHs() != 3
               for i, a in substituents):
            return
        if ipso == link[0]:
            if len(substituents) != 2:
                return
            para = ring[(pos+3) % 6]
    return para


def _refine_eas_scores(mol, scores):
    """Keep all sites; zero removes a positive vote in signed EAS ranking."""
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) != 1 or len(rings[0]) != 6 or len(Chem.GetMolFrags(mol)) != 1:
        return scores
    ring = rings[0]
    if not all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6
               and mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
        return scores
    groups = {i: mol.GetAtomWithIdx(j).GetAtomicNum()
              for i, j in mol.GetSubstructMatches(_SIMPLE)}
    if len(groups) not in (2, 3) or set(ring) - groups.keys() != scores.keys():
        return scores

    # A phenolic donor outweighs competing halogen votes if an open
    # ortho/para site remains. Don't extrapolate to other mixed directors.
    phenol = list(groups.values()).count(8) == 1 and set(groups.values()) <= {8, 17, 35}
    crowded = set()
    meta_to_oh = set()
    for pos, site in enumerate(ring):
        if site not in scores:
            continue
        if ring[pos - 1] in groups and ring[(pos + 1) % 6] in groups:
            crowded.add(site)
        if phenol and 8 in (groups.get(ring[pos - 2]), groups.get(ring[(pos + 2) % 6])):
            meta_to_oh.add(site)

    # Require a better-scoring, less crowded alternative. In particular,
    # don't demote all sites of a 1,3,5-trisubstituted benzene.
    disfavored = crowded | meta_to_oh
    best_open = max((s for i, s in scores.items() if i not in disfavored), default=0)
    return {i: 0.0 if i in disfavored and 0 < s < best_open else s
            for i, s in scores.items()}
