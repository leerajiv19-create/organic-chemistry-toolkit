"""Thermal electrocyclic endpoints for isolated carbon frameworks."""

from itertools import pairwise

from rdkit import Chem

from ._exam_stereo import _TAGS, _parity
from ._exam_workups import _row

_OPEN = "thermal cyclohexadiene opening"
_CLOSE = "thermal pentadienyl cation closure"
_KEYS = {_OPEN, _CLOSE}
_KINDS = {_OPEN: "disrotatory electrocyclic opening", _CLOSE: "conrotatory electrocyclic closure"}
_SOURCE = {
    _OPEN: Chem.MolFromSmarts("[CX4;!H0]1-C=C-C=C-[CX4;!H0]-1"),
    _CLOSE: Chem.MolFromSmarts("[C;!H0]=C-[C+]-C=[C;!H0]"),
}
_TARGET = {
    _OPEN: Chem.MolFromSmarts("C=C-C=C-C=C"),
    _CLOSE: Chem.MolFromSmarts("C1-[C+]-C=C-C-1"),
}
_STEREO = {
    _OPEN: "6 electrons, disrotatory: the central chain arms remain cis. Cis end groups "
           "turn both outward or both inward; trans groups turn one each way.",
    _CLOSE: "4 electrons, conrotatory: like end geometries relative to the chain give "
            "trans groups; unlike give cis. Both senses included, racemic for an "
            "enantiomeric pair under achiral conditions.",
}


def _register(add):
    add(_OPEN, _KINDS[_OPEN], "The saturated ring bond opens as both pi bonds shift to form a triene.",
        "Heat; isolated 1,3-cyclohexadiene with CH2 or configured CHR ends (alkyl or D).",
        "C[C@H]1C=CC=C[C@H]1C", _OPEN)
    add(_CLOSE, _KINDS[_CLOSE], "One pi pair joins the termini; the other forms a double bond "
        "to the original cation. The product charge is delocalized.",
        "Heat; open pentadienyl cation drawn with central charge, CH2 or geometry-defined CHR ends.",
        "C/C=C/[CH+]/C=C/C", _CLOSE)


def _ends(chain):
    return chain, chain[::-1]


def _ref(m, chain):
    return next((n.GetIdx() for n in m.GetAtomWithIdx(chain[0]).GetNeighbors()
                 if n.GetIdx() not in chain), None)


def _site(m, key):
    if (key not in _KEYS or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or m.GetNumBonds() - m.GetNumAtoms() + 1 != int(key == _OPEN)
            or any(a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   or not (a.GetAtomicNum() == 6 or a.GetAtomicNum() == 1 and a.GetIsotope() == 2)
                   for a in m.GetAtoms())
            or sum(bool(a.GetFormalCharge()) for a in m.GetAtoms()) != int(key == _CLOSE)
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return None
    site = m.GetSubstructMatch(_SOURCE[key])
    if not site:
        return None
    for end in _ends(site):
        if _ref(m, end) is None:
            continue
        if key == _OPEN:
            if m.GetAtomWithIdx(end[0]).GetChiralTag() not in _TAGS:
                return None
        elif m.GetBondBetweenAtoms(*end[:2]).GetStereo() in (
                Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            return None
    if key == _CLOSE:
        # Use a single consistent allyl resonance drawing, even after renumbering.
        ranks = Chem.CanonicalRankAtoms(Chem.Mol(m))
        site = max(_ends(site), key=lambda s: (m.GetAtomWithIdx(s[1]).GetDegree(), ranks[s[1]]))
    return site


def _resolve(m, stages):
    if stages == (("heat",),):
        return next((key for key in _KEYS if _site(m, key)), None)
    return None


def _geometry(graph, a, b, left, right, cis):
    bond = graph.GetBondBetweenAtoms(a, b)
    refs = (left, right) if bond.GetBeginAtomIdx() == a else (right, left)
    bond.SetStereoAtoms(*refs)
    bond.SetStereo(Chem.BondStereo.STEREOCIS if cis else Chem.BondStereo.STEREOTRANS)


def _products(m, site, opening):
    base = Chem.RWMol(m)
    for bond in base.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
    if opening:
        base.RemoveBond(site[0], site[-1])
        for i in (site[0], site[-1]):
            base.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    else:
        base.AddBond(site[0], site[-1], Chem.BondType.SINGLE)
        base.GetAtomWithIdx(site[2]).SetFormalCharge(0)
        base.GetAtomWithIdx(site[1]).SetFormalCharge(1)
    for i, (a, b) in enumerate(pairwise(site)):
        double = i % 2 == 0 if opening else i == 2
        base.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE if double else Chem.BondType.SINGLE)
    Chem.SanitizeMol(base)
    return _distinct(_rotations(m, base, site, opening), site, opening)


def _rotations(m, base, site, opening):
    from .templates import _pi_faces

    for sense in (0, 1):
        graph = Chem.Mol(base)
        if opening:
            _geometry(graph, site[2], site[3], site[1], site[4], True)
        for side, end in enumerate(_ends(site)):
            ref = _ref(m, end)
            if ref is None:
                continue
            a, b, c = end[:3]
            if opening:
                # Reversing traversal at the other end reverses local parity.
                face = _parity(m.GetAtomWithIdx(a), end[-1], b, ref) ^ side
                _geometry(graph, a, b, ref, c, face == sense)
            else:
                # In opposite traversal frames conrotation gives equal local
                # parities for like geometries. Reference the chain, not CIP.
                _, sign = _pi_faces(m, (a, b), c)
                atom = graph.GetAtomWithIdx(a)
                atom.SetChiralTag(_TAGS[0])
                if _parity(atom, end[-1], b, ref) != (sense ^ (sign < 0)):
                    atom.InvertChirality()
        Chem.SetDoubleBondNeighborDirections(graph)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        yield graph


def _distinct(graphs, site, opening):
    variants = set()
    for graph in graphs:
        smiles = Chem.MolToSmiles(graph)
        if not opening and variants:
            # Symmetric cis products can differ only by the localization of
            # the allylic charge. Don't count those as an enantiomeric pair.
            graph.GetAtomWithIdx(site[1]).SetFormalCharge(0)
            graph.GetAtomWithIdx(site[3]).SetFormalCharge(1)
            graph.GetBondBetweenAtoms(*site[1:3]).SetBondType(Chem.BondType.DOUBLE)
            graph.GetBondBetweenAtoms(*site[2:4]).SetBondType(Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            if Chem.MolToSmiles(graph) in variants:
                return [min(variants | {smiles})]
        variants.add(smiles)
    return sorted(variants)


def _predict(m, key, medium, temperature, notes):
    site = _site(m, key)
    if (not site or medium not in {"", "benzene", "toluene", "xylene"}
            or temperature is not None and temperature <= 25):
        notes.append("Requires heat, an isolated supported carbon framework and specified end geometry.")
        return []
    notes.append("Concerted thermal model; assume accessible overlap. No torquoselectivity or rate assigned.")
    if key == _CLOSE:
        notes.append("One resonance contributor represents the cyclopentenyl cation; no trapping step.")
    rows = []
    for smiles in _products(m, site, key == _OPEN):
        changes = {"thermal_roles": site, "net_inputs": "", "coproducts": ()}
        row = _row(smiles, _KINDS[key], key, "Both rotation senses considered without ranking.",
                   _STEREO[key], changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        rows.append(row)
    return rows


def _same_side(m, a, b, left, right):
    """Read back actual ligand positions, correcting either RDKit reference."""
    bond = m.GetBondBetweenAtoms(a, b)
    refs = set(bond.GetStereoAtoms())
    if len(refs) != 2 or bond.GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
        return None
    cis = bond.GetStereo() in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ)
    return cis == ((left in refs) == (right in refs))


def _allowed(ring, cycle, chain, path, opening):
    """Compare ring faces to alkene sides independently of the generation sense."""
    if opening and not _same_side(chain, path[2], path[3], path[1], path[4]):
        return False
    faces, sides = [], []
    for r, p in zip(_ends(cycle), _ends(path)):
        ref = _ref(chain, p)
        if ref is None:
            if _ref(ring, r) is not None:
                return False
            continue
        atom = ring.GetAtomWithIdx(r[0])
        if atom.GetChiralTag() not in _TAGS:
            return False
        order = [n.GetIdx() for n in atom.GetNeighbors()]
        forward = (order.index(r[1]) - order.index(r[-1])) % 3 == 1
        faces.append(forward == (atom.GetChiralTag() == _TAGS[0]))
        sides.append(_same_side(chain, p[0], p[1], ref, p[2]))
    if None in sides or len(sides) < 2:
        return None not in sides
    # The two local frames traverse the ring in opposite directions.
    cis_ring = faces[0] != faces[1]
    like_ends = sides[0] == sides[1]
    return cis_ring == (like_ends if opening else not like_ends)


def _strip(m, site):
    graph = Chem.RWMol(m)
    for i in (site[0], site[-1]):
        graph.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in graph.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
    return graph


def _endpoint(m, row, key):
    """Undo the candidate's bond shifts and compare the recovered source, including remote stereo."""
    invalid = None, "", "Incorrect thermal sites, inventory, charge, connectivity or stereo transfer."
    site = _site(m, key)
    if (not site or row.template != key or len(row.products) != 1
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("thermal_roles") != site or row.changes.get("net_inputs") != ""
            or row.changes.get("coproducts") != ()):
        return invalid
    target = Chem.MolFromSmiles(row.products[0])
    opening = key == _OPEN
    if (target is None or target.GetNumAtoms() != m.GetNumAtoms()
            or Chem.GetFormalCharge(target) != Chem.GetFormalCharge(m)
            or any(a.GetNumRadicalElectrons() for a in target.GetAtoms())
            or target.GetRingInfo().NumRings() != int(not opening)
            or len(Chem.GetMolFrags(target)) != 1):
        return invalid
    for match in target.GetSubstructMatches(_TARGET[key], uniquify=False):
        if not (_allowed(m, site, target, match, True) if opening else
                _allowed(target, match, m, site, False)):
            continue
        source = _strip(target, match)
        if opening:
            source.AddBond(match[0], match[-1], Chem.BondType.SINGLE)
        else:
            source.RemoveBond(match[0], match[-1])
            source.GetAtomWithIdx(match[1]).SetFormalCharge(0)
            source.GetAtomWithIdx(match[2]).SetFormalCharge(1)
        for i, (a, b) in enumerate(pairwise(match)):
            order = m.GetBondBetweenAtoms(site[i], site[i + 1]).GetBondType()
            source.GetBondBetweenAtoms(a, b).SetBondType(order)
        if (not Chem.SanitizeMol(source, catchErrors=True)
                and Chem.MolToSmiles(source) == Chem.MolToSmiles(_strip(m, site))):
            return target, _KINDS[key], "Verified reverse bond shifts, charge, end geometry and ring faces."
    return invalid


def _path(m, row, key):
    from ._carbonyl_flow import _Replay

    target, title, note = _endpoint(m, row, key)
    if target is None:
        raise ValueError(note)
    site = row.changes["thermal_roles"]
    path = _Replay(m, None)
    if key == _OPEN:
        a, b, c, d, e, f = site
        path.step(title, ((f, a), (a, b), .35), ((b, c), (c, d), .35), ((d, e), (e, f), .35))
    else:
        a, b, c, d, e = site
        path.step(title, ((a, b), (a, e), .35), ((d, e), (c, d), .35))
    for bond in path.state.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
    for i in (site[0], site[-1]):
        path.state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for graph in _rotations(m, path.state, site, key == _OPEN):
        if Chem.MolToSmiles(graph) == row.products[0]:
            return [(*path.steps[0][:3], graph)]
    raise ValueError("Thermal electron transfers did not reproduce the requested stereoisomer.")
