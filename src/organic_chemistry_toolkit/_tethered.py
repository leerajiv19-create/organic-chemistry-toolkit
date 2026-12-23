"""Unranked exo-tet closures on flexible saturated tethers, before any workup."""

from rdkit import Chem

from ._site_reasoning import _DISPLACE, _analyze


def _tethered_moves(mol):
    """Generate one concerted displacement per eligible donor and leaving bond."""
    if not mol.HasSubstructMatch(_DISPLACE):
        return
    sites = _analyze(mol)
    atom = mol.GetAtomWithIdx
    donors = []
    for site in sites:
        if site["role"] != "nucleophile" or site["kind"] not in ("anion", "amine"):
            continue
        n = site["atom"]
        donor = atom(n)
        # Restrict even anionic N to simple alkyl substituents. No implicit
        # activation of alcohols, amides or resonance-stabilized anions.
        if donor.GetAtomicNum() not in (7, 8, 16) or donor.IsInRing():
            continue
        if all(a.GetAtomicNum() == 1 or _alkyl(a) for a in donor.GetNeighbors()):
            donors.append(n)
    if not donors:
        return

    centers = {s["atom"] for s in sites if s["role"] == "electrophile"
               and s["kind"] in ("primary sp3 carbon", "secondary sp3 carbon")
               and not s["adjacent_quaternary"] and not s["ring"]}
    fragment = {i: f for f, group in enumerate(Chem.GetMolFrags(mol)) for i in group}
    for site in sites:
        if site["role"] != "leaving group" or site["center"] not in centers:
            continue
        i, x = site["center"], site["atom"]
        if atom(x).GetFormalCharge():
            continue
        for n in donors:
            if fragment[n] != fragment[i]:
                continue
            path = Chem.GetShortestPath(mol, n, i)
            # Include vicinal epoxide/thiirane/aziridine formation and
            # five/six-membered rings. Other sizes are outside this model.
            if len(path) not in (3, 5, 6) or x in path:
                continue
            if all(_alkyl(atom(j)) and not atom(j).IsInRing() for j in path[1:]):
                yield "intramolecular substitution", [(n, (n, i)), ((i, x), x)]


def _alkyl(atom):
    return (atom.GetAtomicNum() == 6 and not atom.GetFormalCharge()
            and atom.GetHybridization() == Chem.HybridizationType.SP3)


_LOSS = Chem.MolFromSmarts("[C;X4;!H0;+0;R0]-[Cl,Br,I,$([O;X2]-S(=O)(=O)-[#6]);+0]")


def _review_closure(atoms, after, first, second):
    """Check mapped snapshots independently via the product ring and departing bond."""
    n, i = first["target"]
    x = second["target"]
    if first["source"] != n or second["source"] != [i, x] or len({n, i, x}) != 3:
        raise ValueError("Closure requires donor and leaving-bond pairs at the same carbon.")
    donor, center, leaving = atoms[n], atoms[i], atoms[x]
    before = center.GetOwningMol()
    if ((center.GetIdx(), leaving.GetIdx()) not in before.GetSubstructMatches(_LOSS)
            or any(a.GetIdx() != leaving.GetIdx() and a.GetAtomicNum() not in (1, 6)
                   for a in center.GetNeighbors())
            or any(sum(b.GetAtomicNum() == 6 for b in a.GetNeighbors()) == 4
                   for a in center.GetNeighbors() if a.GetAtomicNum() == 6)):
        raise ValueError("Expected a primary or secondary alkyl halide or sulfonate.")
    if ((donor.GetAtomicNum(), donor.GetFormalCharge()) not in ((8, -1), (16, -1), (7, -1), (7, 0))
            or any(a.GetAtomicNum() != 1 and (a.GetAtomicNum() != 6 or a.GetDegree() != 4
                                              or a.GetFormalCharge()) for a in donor.GetNeighbors())):
        raise ValueError("Expected an alkoxide, thiolate or available nitrogen donor.")
    product = after[i].GetOwningMol()
    join = product.GetBondBetweenAtoms(after[n].GetIdx(), after[i].GetIdx())
    if join is None or not any(join.IsInRingSize(size) for size in (3, 5, 6)):
        raise ValueError("The new bond must close a supported ring.")
    # A new ring alone is insufficient if the substrate was already polycyclic.
    path = Chem.GetShortestPath(before, donor.GetIdx(), center.GetIdx())
    if (not path or donor.IsInRing() or any(
            a.IsInRing() or a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetDegree() != 4
            for a in map(before.GetAtomWithIdx, path[1:]))):
        raise ValueError("Expected a connected acyclic saturated carbon tether.")
