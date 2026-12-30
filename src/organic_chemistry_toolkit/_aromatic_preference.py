"""Qualitative preferences for aromatic substitution."""

from rdkit import Chem

_SIMPLE = Chem.MolFromSmarts("[c]-[Cl,Br,CH3,OH,$([N+](=O)[O-])]")
_AMINOPYRAZOLE = Chem.MolFromSmarts("[NH2]-c1[cH]cnn1")


def _five_ring_sites(mol):
    """Aromatic five-membered heterocycles with an available C-H site."""
    for r in mol.GetRingInfo().AtomRings():
        if len(r) != 5:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in r]
        if (all(a.GetIsAromatic() for a in atoms)
                and any(a.GetAtomicNum() != 6 for a in atoms)
                and any(a.GetAtomicNum() == 6 and a.GetTotalNumHs() for a in atoms)):
            yield r


def _five_ring_bromination(mol):
    """None preserves ordinary EAS; an empty vote means unresolved competition."""
    info = mol.GetRingInfo()
    five = list(_five_ring_sites(mol))
    if not five:
        return None
    # A six-ring director vote cannot compare a benzenoid site with a
    # five-ring C-H. Require one isolated donor ring and simple competitors.
    if len(five) != 1 or len(Chem.GetMolFrags(mol)) != 1:
        return {}
    ring, = five
    atoms = [mol.GetAtomWithIdx(i) for i in ring]
    hetero = [a for a in atoms if a.GetAtomicNum() != 6]
    amino = mol.GetSubstructMatch(_AMINOPYRAZOLE)
    if amino and set(amino[1:]) == set(ring):
        # C4 is adjacent to the amino donor and avoids attack at C3/C5
        # next to ring nitrogen. Require a free, conjugated amino group.
        preferred = {amino[2]}
    elif len(hetero) == 1 and hetero[0].GetAtomicNum() in (7, 8, 16):
        # Alpha attack on pyrrole, furan or thiophene delocalizes the
        # sigma-complex charge. Don't choose between inequivalent alphas.
        alpha = {a.GetIdx() for a in hetero[0].GetNeighbors() if a.GetIdx() in ring}
        preferred = {i for i in alpha if mol.GetAtomWithIdx(i).GetTotalNumHs()}
        if any(a.GetDegree() > 2 and a.GetIdx() not in alpha
               for a in atoms if a.GetAtomicNum() == 6):
            return {}
    else:
        return {}

    alkyl_votes = 0
    for a in mol.GetAtoms():
        i = a.GetIdx()
        if a.GetFormalCharge() or a.GetNumRadicalElectrons() or info.NumAtomRings(i) > 1:
            return {}
        if i in ring or (amino and i == amino[0]):
            continue
        if a.GetAtomicNum() == 6:
            if a.GetIsAromatic() and a.IsInRingSize(6):
                alkyl_votes += sum(n.GetHybridization() == Chem.HybridizationType.SP3
                                   and n.GetAtomicNum() == 6 for n in a.GetNeighbors())
                if alkyl_votes > 1:
                    return {}
                continue
            if a.GetHybridization() == Chem.HybridizationType.SP3:
                continue
        if a.GetAtomicNum() in (9, 17, 35, 53) and any(
                n.GetIsAromatic() and n.IsInRingSize(6) for n in a.GetNeighbors()):
            continue
        # Includes activated arene competitors and withdrawing groups on
        # the heterocycle. A local preference need not win across rings.
        return {}
    return {i: 1.0 for i in preferred}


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
