"""Conditional net ketalization after osmylation and an explicit acid workup."""

from rdkit import Chem

from ._exam_workups import _row
from .planning import _stereospecific_alkene_addition

_NAME = "syn dihydroxylation then intramolecular ketalization"
_MECHANISM = "dihydroxylation and ketalization"
_INPUTS = "O=[Os](=O)(=O)=O.O.O"
_EXTRAS = ("O=[Os](=O)(O)O", "O")
_KETONE = Chem.MolFromSmarts("[#6]-[CX3;!R](=[OX1])-[#6]")
_ALKENE = Chem.MolFromSmarts("[CH;!R]=[CH,CH2;!R]")
_TAGS = (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW)


def _site(m):
    """One simple ketone, one alkene and two or three flexible spacer carbons."""
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds()) != 2):
        return None
    ketone, alkene = m.GetSubstructMatch(_KETONE), m.GetSubstructMatch(_ALKENE)
    if not ketone or not alkene:
        return None
    left, k, oxygen, right = ketone
    chain = min((Chem.GetShortestPath(m, k, i) for i in alkene), key=len)
    if len(chain) not in (4, 5) or any(m.GetAtomWithIdx(i).IsInRing() for i in chain):
        return None
    near = chain[-1]
    far = next(i for i in alkene if i != near)
    other = left if right == chain[1] else right
    return near, far, k, oxygen, other, *chain[1:-1]


def _sites(site):
    return {n: (0, i) for n, i in enumerate(site, 1)}


def _predict(m, medium, temperature, notes, enumerate_faces):
    site = _site(m)
    if not site:
        return []
    near, far, k, oxygen, _, *spacer = site
    size = len(spacer) + 3
    diol = Chem.RWMol(m)
    bond = diol.GetBondBetweenAtoms(near, far)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    bond.SetBondType(Chem.BondType.SINGLE)
    for atom in diol.GetAtoms():
        atom.SetIntProp("react_atom_idx", atom.GetIdx())
        atom.ClearProp("old_mapno")
    for n, i in enumerate((near, far), 1):
        diol.GetAtomWithIdx(i).SetIntProp("old_mapno", n)
        diol.AddBond(i, diol.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(diol)
    variants = (_stereospecific_alkene_addition(m, diol, atomic_num=8, anti=False)
                if enumerate_faces else (diol,))
    # The one-atom O bridge constrains the two bridgeheads. In the written
    # order below they have matching tags; independent ketal epimers would
    # require the short bridge to span opposite faces.
    bridges = [Chem.MolFromSmarts(f"[#6][C{t}]12" + "[C]" * len(spacer)
                                  + f"[C{t}H](O1)CO2") for t in ("@", "@@")]
    rows = []
    for variant in variants:
        graph = Chem.RWMol(variant)
        for i in (m.GetNumAtoms(), m.GetNumAtoms() + 1):
            graph.AddBond(k, i, Chem.BondType.SINGLE)
        graph.RemoveAtom(oxygen)
        Chem.SanitizeMol(graph)
        assigned = variant.GetAtomWithIdx(near).GetChiralTag() in _TAGS
        if assigned:
            for tag in _TAGS:
                graph.GetAtomWithIdx(k - int(oxygen < k)).SetChiralTag(tag)
                if any(graph.HasSubstructMatch(q, useChirality=True) for q in bridges):
                    break
            else:
                continue
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        changes = {"diol_trap": site, "ring_sizes": (5, size), "net_inputs": _INPUTS,
                   "coproducts": _EXTRAS, "broken_bonds": [(k, oxygen)]}
        row = _row(Chem.MolToSmiles(graph), _MECHANISM, _NAME,
                   f"Conditional closure at ketone C[{k}] gives a five-membered ketal "
                   f"and a {size}-membered tether ring.",
                   "Both syn C–O bonds are retained. " + (
                       "The short bridge constrains the ketal configuration; neither face is preferred."
                       if assigned else "New configurations are unresolved."),
                   changes)
        row["sites"] = _sites(site)
        rows.append(row)
    notes.append("Acid catalyzes reversible hemiketal formation and dehydration; a second "
                 "diol oxygen closes the ketal and acid is regenerated. Water removal shifts "
                 "the equilibrium toward ketal; aqueous acid can reopen it. No preference "
                 "over the open diol is assigned. Net model only.")
    return rows


def _orient(graph, center, order, face):
    # Implicit H, if present, is last in both orders.
    indices = [order.index(a.GetIdx()) for a in graph.GetAtomWithIdx(center).GetNeighbors()]
    swaps = sum(x > y for j, x in enumerate(indices) for y in indices[j + 1:])
    graph.GetAtomWithIdx(center).SetChiralTag(_TAGS[(face + swaps) % 2])


def _endpoint(m, row, key):
    """Independent net edit and local parity check, without predicting a diol."""
    site = _site(m)
    invalid = None, "", "Incorrect osmylation/ketal sites, inventory or bridge stereochemistry."
    if (not site or key not in {"OsO4", "OsO4 then H+", "OsO4 then H3O+", "OsO4 then acid"}
            or row.template != _NAME
            or row.sites != _sites(site) or row.changes.get("diol_trap") != site
            or row.changes.get("net_inputs") != _INPUTS or row.changes.get("coproducts") != _EXTRAS
            or row.changes.get("ring_sizes") != (5, len(site) - 2)):
        return invalid
    near, far, k, oxygen, other, *spacer = site
    if row.changes.get("broken_bonds") != [(k, oxygen)]:
        return invalid
    stereo = m.GetBondBetweenAtoms(near, far).GetStereo()
    tail = [a.GetIdx() for a in m.GetAtomWithIdx(far).GetNeighbors() if a.GetIdx() != near]
    graph = Chem.RWMol(m)
    graph.RemoveBond(k, oxygen)
    graph.RemoveBond(near, far)
    graph.AddBond(near, far, Chem.BondType.SINGLE)
    a, b = (graph.AddAtom(Chem.Atom(8)) for _ in range(2))
    for i, j in ((near, a), (a, k), (far, b), (b, k)):
        graph.AddBond(i, j, Chem.BondType.SINGLE)
    trans = stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
    faces = [None]
    if not tail or trans or stereo in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS):
        faces += [0, 1]
    for face in faces:
        target = Chem.RWMol(graph)
        if face is not None:
            _orient(target, k, [other, a, b, spacer[0]], face)
            _orient(target, near, [spacer[-1], a, far], face)
            if tail:
                _orient(target, far, [near, b, tail[0]], face ^ trans)
        target.RemoveAtom(oxygen)
        Chem.SanitizeMol(target)
        Chem.AssignStereochemistry(target, cleanIt=True, force=True)
        if row.products == (Chem.MolToSmiles(target),):
            return target, _MECHANISM, "Checked net ketal connectivity, bridge and syn retention."
    return invalid
