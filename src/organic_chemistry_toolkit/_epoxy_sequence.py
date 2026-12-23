"""Ordered peracid oxidation and aqueous basic epoxide opening."""

from rdkit import Chem

from ._exam_stereo import _TAGS, _parity
from ._exam_workups import _row

_KEY = "mCPBA then aqueous hydroxide"
_KIND = "epoxidation then basic epoxide opening"
_INPUTS = "OOC(=O)c1cccc(Cl)c1.[OH-].[OH-]"
_EXTRAS = ("O=C([O-])c1cccc(Cl)c1", "[OH-]")
_BRIDGE = Chem.MolFromSmarts("[CH]1-[CH2]-[CH]-[C]-1(-[CH3])-[CH3]")
_BASE = Chem.MolFromSmiles(_INPUTS).GetNumAtoms() - 2


def _register(add):
    add(_KEY + "|mCPBA then NaOH|mCPBA then KOH", _KIND,
        "Syn oxygen transfer followed by backside attack and protonation gives an anti diol.",
        "One isolated hydrocarbon alkene; assume excess aqueous hydroxide after epoxidation. "
        "Model less substituted opening, not acid rearrangement or rates.", "C1=CCCCC1", _KEY)


def _site(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() for a in m.GetAtoms())):
        return None
    bonds = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if len(bonds) != 1 or bonds[0].GetBondType() != Chem.BondType.DOUBLE:
        return None
    bond = bonds[0]
    a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if min(m.GetAtomWithIdx(i).GetDegree() for i in (a, b)) == 3:
        return None  # neither carbon supports ordinary basic SN2 opening
    rings = [r for r in m.GetRingInfo().AtomRings() if a in r and b in r]
    if rings:
        # A bridge can give multiple cycles through the same alkene. Require
        # the same two cis chain arms in each, excluding bridgehead alkenes.
        arms = set()
        for ring in rings:
            if not 5 <= len(ring) <= 7:
                return None
            arms.add(tuple(next(n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()
                                if n.GetIdx() in ring and n.GetIdx() != j)
                           for i, j in ((a, b), (b, a))))
        if len(arms) != 1:
            return None
        return a, b, *arms.pop(), False
    if any(s.type == Chem.StereoType.Bond_Double and s.specified != Chem.StereoSpecified.Specified
           for s in Chem.FindPotentialStereo(m)):
        return None
    refs = tuple(bond.GetStereoAtoms())
    if not refs:
        refs = tuple(next((n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()
                           if n.GetIdx() != j), None) for i, j in ((a, b), (b, a)))
    return a, b, *refs, bond.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)


def _resolve(m, stages):
    if len(stages) != 2 or stages[0] not in {("mcpba",), ("m-cpba",)}:
        return None
    base = [s for s in stages[1] if s != "h2o"]
    if (len(base) == 1 and stages[1].count("h2o") <= 1
            and base[0] in {"naoh", "koh", "oh-", "aqueous naoh", "aqueous koh", "aqueous hydroxide"} and _site(m)):
        return _KEY
    return None


def _open_face(m, graph, retained, oxygen):
    """Compare a gem-dimethyl bridge with a methylene bridge on a rigid bicyclo[3.1.1] core."""
    from .chmc42 import _ring_face

    if m.GetNumBonds() != m.GetNumAtoms() + 1:
        return None
    match = m.GetSubstructMatch(_BRIDGE)
    if not match:
        return None
    left, small, right, bulky, _, _ = match
    ring = next((r for r in m.GetRingInfo().AtomRings() if len(r) == 6
                 and {left, right, small, retained} <= set(r) and bulky not in r), None)
    if not ring or m.GetAtomWithIdx(retained).GetDegree() != 3:
        return None
    # Require an adjacent bridgehead and no competing allylic branch.
    if not any(m.GetBondBetweenAtoms(retained, i) for i in (left, right)):
        return None
    if any(m.GetAtomWithIdx(i).GetDegree() != 2 for i in ring if i not in (left, right, retained)):
        return None
    faces = {_ring_face(m, ring, i, bulky) for i in (left, right)}
    if len(faces) == 1 and None not in faces:
        return _ring_face(graph, ring, retained, oxygen) not in faces
    return None


def _epoxides(m, site):
    a, b, left, right, trans = site
    graph = Chem.RWMol(m)
    bond = graph.GetBondBetweenAtoms(a, b)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    bond.SetBondType(Chem.BondType.SINGLE)
    for edge in graph.GetBonds():
        edge.SetBondDir(Chem.BondDir.NONE)
    oxygen = graph.AddAtom(Chem.Atom(8))
    for i in (a, b):
        graph.AddBond(i, oxygen, Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    # With references on the same side, syn delivery gives opposite
    # parities when each end is viewed toward the other.
    for face in (0, 1):
        epoxide = Chem.Mol(graph)
        for i, j, ref, sign in ((a, b, left, face), (b, a, right, face ^ 1 ^ trans)):
            if ref is not None:
                atom = epoxide.GetAtomWithIdx(i)
                atom.SetChiralTag(_TAGS[0])
                if _parity(atom, j, oxygen, ref) != sign:
                    atom.InvertChirality()
        Chem.AssignStereochemistry(epoxide, cleanIt=True, force=True)
        yield epoxide


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if not site or medium not in {"", "water", "h2o", "aqueous", "aq"}:
        notes.append("Require one hydrocarbon alkene with defined geometry and an accessible "
                     "nontertiary opening site, followed by aqueous base.")
        return []
    notes.append("Assume excess aqueous hydroxide in stage two: neutralize chlorobenzoic acid, "
                 "open the epoxide and protonate with water. Spectator cations omitted. "
                 "Assume backside access; rearrangements and rates are not modeled.")
    a, b = site[:2]
    oxygen = m.GetNumAtoms()
    rows = {}
    for epoxide in _epoxides(m, site):
        for attack, keep in ((a, b), (b, a)):
            diff = m.GetAtomWithIdx(attack).GetDegree() - m.GetAtomWithIdx(keep).GetDegree()
            if diff > 0:
                continue
            preferred = _open_face(m, epoxide, keep, oxygen)
            reason = ("Less substituted opening." if diff else "Equal substitution; either site considered.")
            if preferred is not None:
                reason += (" Epoxidation opposite the gem-dimethyl bridge avoids crowding." if preferred
                           else " Epoxidation on the gem-dimethyl bridge side is more crowded.")
            else:
                reason += " Epoxidation faces unranked."
            graph = Chem.RWMol(epoxide)
            graph.RemoveBond(attack, oxygen)
            graph.AddBond(attack, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
            # Incoming and departing O are each last in their neighbor lists.
            graph.GetAtomWithIdx(attack).InvertChirality()
            Chem.SanitizeMol(graph)
            Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
            tags = tuple(int(graph.GetAtomWithIdx(i).GetChiralTag()) for i in (attack, keep))
            changes = {"epoxy_sequence": (attack, keep, *tags), "net_inputs": _INPUTS,
                       "coproducts": _EXTRAS, "bond_order_changes": [(a, b, 2, 1)],
                       "formed_bonds": [(keep, oxygen), (attack, oxygen + _BASE + 1)]}
            smiles = Chem.MolToSmiles(graph)
            row = _row(smiles, _KIND, _KEY, reason,
                       f"Syn epoxidation, then backside attack at C[{attack}] with inversion "
                       f"and retention at C[{keep}] gives anti addition.", changes)
            row.update(sites={1: (0, attack), 2: (0, keep)}, within=int(bool(preferred)))
            if preferred is False:
                row["site_disadvantage"] = reason
            rows.setdefault(smiles, row)
    return [rows[s] for s in sorted(rows)]


def _endpoint(m, row):
    """Independent net anti addition, without constructing the epoxide."""
    from .planning import _stereospecific_alkene_addition

    invalid = None, _KIND, "Inconsistent opening site, inventory or anti stereochemistry."
    site = _site(m)
    event = row.changes.get("epoxy_sequence")
    if (not site or row.template != _KEY or row.mechanism != _KIND
            or not isinstance(event, tuple) or len(event) != 4
            or row.changes.get("net_inputs") != _INPUTS or row.changes.get("coproducts") != _EXTRAS):
        return invalid
    a, b, left, right, _ = site
    attack, keep = event[:2]
    n = m.GetNumAtoms()
    if ({attack, keep} != {a, b} or row.sites != {1: (0, attack), 2: (0, keep)}
            or m.GetAtomWithIdx(attack).GetDegree() > m.GetAtomWithIdx(keep).GetDegree()
            or row.changes.get("bond_order_changes") != [(a, b, 2, 1)]
            or row.changes.get("formed_bonds") != [(keep, n), (attack, n + _BASE + 1)]):
        return invalid
    source = Chem.Mol(m)
    double = source.GetBondBetweenAtoms(a, b)
    if double.IsInRing():
        double.SetStereoAtoms(left, right)
        double.SetStereo(Chem.BondStereo.STEREOCIS)
    graph = Chem.RWMol(m)
    for atom in graph.GetAtoms():
        atom.SetIntProp("react_atom_idx", atom.GetIdx())
    for edge in graph.GetBonds():
        edge.SetBondDir(Chem.BondDir.NONE)
    graph.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)
    graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
    for label, i in enumerate((attack, keep), 1):
        graph.GetAtomWithIdx(i).SetIntProp("old_mapno", label)
        graph.AddBond(i, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    for expected in _stereospecific_alkene_addition(source, graph, atomic_num=8, anti=True):
        tags = tuple(int(expected.GetAtomWithIdx(i).GetChiralTag()) for i in (attack, keep))
        if tags == event[2:] and row.products == (Chem.MolToSmiles(expected),):
            return expected, _KIND, "Verified net anti addition and retained remote configuration."
    return invalid


def _path(m, row):
    from ._carbonyl_flow import _Replay

    expected, _, note = _endpoint(m, row)
    if expected is None:
        raise ValueError(note)
    attack, keep = row.changes["epoxy_sequence"][:2]
    o = m.GetNumAtoms()
    inner, acyl, carbonyl = o + 1, o + 2, o + 3
    base, nucleophile = o + _BASE, o + _BASE + 1
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_INPUTS)), [o])
    h = p.hydrogen(o)
    p.step("Concerted syn oxygen transfer; release meta-chlorobenzoic acid",
           ((attack, keep), (keep, o), .35), ((o, h), (o, attack), .35),
           ((acyl, carbonyl), (carbonyl, h), .35), ((o, inner), (inner, acyl), .35))
    p.state.GetBondBetweenAtoms(attack, keep).SetStereo(Chem.BondStereo.STEREONONE)
    for edge in p.state.GetBonds():
        edge.SetBondDir(Chem.BondDir.NONE)
    expected.GetAtomWithIdx(attack).InvertChirality()
    for epoxide in _epoxides(m, _site(m)):
        if all(epoxide.GetAtomWithIdx(i).GetChiralTag() == expected.GetAtomWithIdx(i).GetChiralTag()
               for i in (attack, keep)):
            for i in (attack, keep):
                p.state.GetAtomWithIdx(i).SetChiralTag(epoxide.GetAtomWithIdx(i).GetChiralTag())
            break
    else:
        raise ValueError("No syn epoxide for the requested anti diol.")
    p.proton("Add aqueous base: neutralize the acid to chlorobenzoate and water", carbonyl, base)
    p.step("Hydroxide opens the epoxide from behind; form alkoxide",
           (nucleophile, (nucleophile, attack), .35), ((attack, o), o, -.35))
    p.state.GetAtomWithIdx(attack).InvertChirality()
    p.proton("Water protonates the alkoxide and regenerates hydroxide", base, o)
    if not p.matches(row.products[0], _EXTRAS):
        raise ValueError("Diol, chlorobenzoate or hydroxide mismatch.")
    return p.steps
