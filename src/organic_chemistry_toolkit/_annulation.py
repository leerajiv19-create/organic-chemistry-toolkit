"""Topology screen for aldol closure of activated Michael adducts."""

from rdkit import Chem

_KETONE = Chem.MolFromSmarts("[CX3;$(C([#6])([#6])=O)]=O")
_ESTER = Chem.MolFromSmarts("[CX3](=O)O[CH3,$([CH2][CH3])]")


def _alkoxide(m):
    """Assume the alkoxide matching a methyl or ethyl ester."""
    ester = m.GetSubstructMatch(_ESTER)
    if ester:
        return "[O-]C" if m.GetAtomWithIdx(ester[-1]).GetTotalNumHs() == 3 else "[O-]CC"
    return "[OH-]"


def _activated_pairs(m):
    """Yield ketone pairs, never the activating ester as an aldol acceptor."""
    ketones = m.GetSubstructMatches(_KETONE)
    esters = m.GetSubstructMatches(_ESTER)
    count = len(ketones) + len(esters)
    if ((len(ketones), len(esters)) not in {(3, 0), (2, 1), (2, 2)}
            or len({m.GetAtomWithIdx(hit[-1]).GetTotalNumHs() for hit in esters}) > 1
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != count + len(esters)
            or sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds()) != count):
        return
    rings = []
    for ring in m.GetRingInfo().AtomRings():
        if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        if (len(ring) not in (5, 6) or any(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring)):
            return
        rings.append(set(ring))
    if len(rings) + bool(esters) != 1:
        return
    carbonyls = {c for c, _ in ketones} | {hit[0] for hit in esters}
    for donor, ox in ketones:
        for acceptor, leaving in ketones:
            if donor == acceptor:
                continue
            path = Chem.GetShortestPath(m, donor, acceptor)
            if len(path) != 5 or any(m.GetAtomWithIdx(i).GetHybridization() != Chem.HybridizationType.SP3
                                     for i in path[1:-1]):
                continue
            # The Michael donor's original alpha carbon is between two
            # carbonyl groups. Retrosynthesis restores its acidic hydrogen.
            activating = {other for other in carbonyls - {donor, acceptor}
                          if any(m.GetBondBetweenAtoms(site, other) for site in (path[1], path[-2]))}
            if not activating:
                continue
            if rings:
                other, = activating
                # Share one edge with the existing ring. A path through
                # three or more ring atoms could instead make a bridge.
                if (rings[0] & set(path) != set(path[-2:]) or other not in rings[0]
                        or not m.GetBondBetweenAtoms(path[-2], other)
                        or m.GetAtomWithIdx(path[-2]).GetDegree() != 4):
                    continue
            for atom in m.GetAtomWithIdx(donor).GetNeighbors():
                a = atom.GetIdx()
                if (a in path or atom.IsInRing() or atom.GetHybridization() != Chem.HybridizationType.SP3
                        or not atom.GetTotalNumHs()):
                    continue
                yield (a, donor, ox, acceptor, leaving), 6, atom.GetTotalNumHs()


def _spiro_pairs(m):
    """A keto aldehyde can close across a single saturated ring junction."""
    rings = [set(r) for r in m.GetRingInfo().AtomRings()
             if not all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    if (len(rings) != 1 or len(rings[0]) not in (5, 6)
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   and 8 not in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum())
                   for b in m.GetBonds())
            or any(a.GetAtomicNum() == 8 and a.GetHybridization() != Chem.HybridizationType.SP2
                   and (a.GetDegree() != 2 or any(n.GetHybridization() != Chem.HybridizationType.SP3
                                                 for n in a.GetNeighbors())) for a in m.GetAtoms())):
        return
    for donor, ox in m.GetSubstructMatches(_KETONE):
        for acceptor, leaving in m.GetSubstructMatches(Chem.MolFromSmarts("[CH]=O")):
            for atom in m.GetAtomWithIdx(donor).GetNeighbors():
                a = atom.GetIdx()
                if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs() or atom.IsInRing():
                    continue
                path = Chem.GetShortestPath(m, a, acceptor)
                if (len(path) not in (5, 6) or path[1] != donor
                        or set(path) & rings[0] != {path[-2]}
                        or any(m.GetAtomWithIdx(i).GetAtomicNum() != 6 or
                               m.GetAtomWithIdx(i).GetHybridization() != Chem.HybridizationType.SP3
                               for i in path[2:-1])):
                    continue
                yield (a, donor, ox, acceptor, leaving), len(path), atom.GetTotalNumHs()
