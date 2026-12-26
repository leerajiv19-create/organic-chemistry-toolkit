"""Allylic and benzylic bromination, one chain propagation cycle."""

from rdkit import Chem

from ._exam_workups import _row
from ._tertiary_capture import _geometry

_KINDS = {
    "allylic bromination": Chem.MolFromSmarts("[C]=[C]-[CX4;!H0]"),
    "benzylic bromination": Chem.MolFromSmarts("[c]-[CX4;!H0]"),
}
_KIND = "resonance-stabilized radical substitution"
_FEED = "[Br].BrBr"
_EXTRAS = ("Br", "[Br]")


def _shift_modes(m, hit, faces):
    if len(hit) != 3:
        return ()
    end, middle, carbon = hit
    # Exclude cumulated systems and potential bridgehead alkenes.
    if (any(m.GetAtomWithIdx(i).GetHybridization() != Chem.HybridizationType.SP2
            for i in (end, middle))
            or any(m.GetRingInfo().NumAtomRings(i) > 1 for i in (middle, carbon))):
        return ()
    if (not faces or m.GetAtomWithIdx(carbon).GetDegree() == 1
            or m.GetBondBetweenAtoms(middle, carbon).IsInRing()):
        return ("fixed",)
    return ("cis", "trans")


def _resonance(radical, hit, mode):
    from ._independent_review import _electron_check

    end, middle, carbon = hit
    old, new = (end, middle), (middle, carbon)
    moves = [(carbon, new, .35), (old, new, -.35), (old, end, .35)]
    other = Chem.Mol(radical)
    other.GetAtomWithIdx(carbon).SetNumRadicalElectrons(0)
    other.GetAtomWithIdx(end).SetNumRadicalElectrons(1)
    other.GetBondBetweenAtoms(*old).SetStereo(Chem.BondStereo.STEREONONE)
    other.GetBondBetweenAtoms(*old).SetBondType(Chem.BondType.SINGLE)
    other.GetBondBetweenAtoms(*new).SetBondType(Chem.BondType.DOUBLE)
    Chem.SanitizeMol(other)
    Chem.SetDoubleBondNeighborDirections(other)
    _geometry(other, radical, middle, carbon, mode)
    # Map numbers must not make equivalent arms distinguishable for E/Z.
    Chem.AssignStereochemistry(other, cleanIt=True, force=True)
    if _electron_check(radical, moves, other, 1) != "pass":
        raise ValueError("Inconsistent allylic radical resonance arrows.")
    return ("Resonance contributor of the same allylic radical (not a kinetic step)",
            radical, moves, other)


def _cycle(m, hit, tag, shift=None):
    from .electron_flow import _propagate

    carbon = hit[-1]
    br = m.GetNumAtoms()
    before = Chem.AddHs(Chem.CombineMols(m, Chem.MolFromSmiles(_FEED)), onlyOnAtoms=[carbon])
    h = next(a.GetIdx() for a in before.GetAtomWithIdx(carbon).GetNeighbors() if a.GetAtomicNum() == 1)
    abstraction = [(br, (br, h), .35), ((carbon, h), (br, h), -.35), ((carbon, h), carbon, .35)]
    radical = _propagate(before, abstraction)
    radical.GetAtomWithIdx(carbon).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    steps = [("Br radical abstracts H to form HBr and a carbon radical", before, abstraction, radical)]
    if shift:
        steps.append(_resonance(radical, hit, shift))
        radical = steps[-1][-1]
        carbon = hit[0]
    pair = (br+1, br+2)
    bond = (carbon, br+1)
    trap = [(carbon, bond, .35), (pair, bond, -.35), (pair, br+2, .35)]
    after = _propagate(radical, trap)
    after.GetAtomWithIdx(carbon).SetChiralTag(Chem.ChiralType.values[tag])
    Chem.AssignStereochemistry(after, cleanIt=True, force=True)
    steps.append(("Carbon radical takes Br from Br₂ and regenerates a Br radical", radical, trap, after))
    return steps


def _predict(m, faces, notes):
    aza = [a for a in m.GetAtoms() if a.GetAtomicNum() == 7]
    if aza and (len(aza) != 1 or not aza[0].GetIsAromatic() or aza[0].GetTotalNumHs()
                or not aza[0].IsInRingSize(6) or aza[0].GetDegree() != 2):
        return None
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 7) or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetIsotope() or a.GetAtomMapNum() for a in m.GetAtoms())):
        return None
    if aza:
        notes.append("Neutral pyridine model. Check protonation at ring nitrogen by HBr and "
                     "further side-chain bromination; no site or face preference assigned.")
    notes.append("Propagation only: NBS maintains low Br₂ by reaction with HBr. The ledger begins "
                 "with Br₂ and a Br radical. Initiation, NBS turnover and termination are omitted.")
    rows = {}
    hits = [(name, hit) for name, query in _KINDS.items() for hit in m.GetSubstructMatches(query)]
    # Retain the direct representative when symmetry makes the two ends equivalent.
    paths = [(name, hit, None) for name, hit in hits]
    paths.extend((name, hit, mode) for name, hit in hits for mode in _shift_modes(m, hit, faces))
    if len(paths) > len(hits):
        notes.append("Direct and shifted capture use the same delocalized allylic radical. "
                     "Only one local allylic transposition is considered.")
    for name, hit, shift in paths:
        carbon = hit[0] if shift else hit[-1]
        for tag in (1, 2) if faces else (0,):
            graph = Chem.RemoveHs(_cycle(m, hit, tag, shift)[-1][-1])
            parts = Chem.MolToSmiles(graph).split(".")
            for extra in _EXTRAS:
                parts.remove(extra)
            product, = parts
            changes = {"radical_capture": (hit, tag), "net_inputs": _FEED, "coproducts": _EXTRAS}
            capture = "Direct trapping"
            if shift:
                changes["allylic_resonance"] = shift
                capture = "Shifted trapping (allylic resonance)"
            row = _row(product, _KIND, name, f"{capture} at C[{carbon}] after H abstraction at C[{hit[-1]}].",
                       "The radical loses local configuration. No face or geometry preference assigned.", changes)
            row["sites"] = {i: (0, j) for i, j in enumerate(hit, 1)}
            rows.setdefault(product, row)
    if len(hits) == 1 and len(paths) > 1 and len(hits[0][1]) == 3:
        # Both routes must arise from one abstraction. In a simple ring,
        # compare trapping at a secondary CH against a shielded tertiary
        # terminus only when alkene substitution points the same way.
        end, middle, carbon = hits[0][1]
        rings = m.GetRingInfo().AtomRings()
        if (not rings and m.GetAtomWithIdx(end).GetTotalNumHs() == 2
                and m.GetAtomWithIdx(middle).GetTotalNumHs() == 1
                and m.GetAtomWithIdx(carbon).GetDegree() == 3
                and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
            reason = ("For a single allylic radical, trapping at the exposed primary end avoids "
                      "the tertiary center and leaves a trisubstituted rather than terminal alkene.")
            notes.append(reason + " Qualitative preference only; no E/Z ratio inferred.")
            for row in rows.values():
                if "allylic_resonance" in row["changes"]:
                    row["priority"] = 1
                else:
                    row["site_disadvantage"] = reason
        if (len(rings) == 1 and len(rings[0]) in (5, 6, 7)
                and {end, middle, carbon} <= set(rings[0])
                and m.GetAtomWithIdx(carbon).GetTotalNumHs() == 2
                and m.GetAtomWithIdx(end).GetDegree() == 3
                and any(n.GetDegree() == 4 for n in m.GetAtomWithIdx(end).GetNeighbors())
                and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
            reason = ("Direct trapping at the less crowded secondary end retains the more substituted "
                      "ring alkene. The tertiary end is shielded by adjacent branching.")
            notes.append(reason + " Qualitative preference only; no face ratio inferred.")
            for row in rows.values():
                if "allylic_resonance" in row["changes"]:
                    row["site_disadvantage"] = reason
                else:
                    row["priority"] = 1
    return list(rows.values())


def _endpoint(m, row):
    invalid = None, "", "Incorrect radical site, inventory or product."
    event = row.changes.get("radical_capture")
    if (row.template not in _KINDS or not isinstance(event, tuple) or len(event) != 2
            or event[0] not in m.GetSubstructMatches(_KINDS[row.template]) or event[1] not in (0, 1, 2)
            or row.changes.get("net_inputs") != _FEED or row.changes.get("coproducts") != _EXTRAS
            or row.sites != {i: (0, j) for i, j in enumerate(event[0], 1)}):
        return invalid
    hit, tag = event
    shift = row.changes.get("allylic_resonance")
    if "allylic_resonance" in row.changes and shift not in _shift_modes(m, hit, bool(tag)):
        return invalid
    graph = Chem.RWMol(m)
    atom = graph.GetAtomWithIdx(hit[-1])
    hs = atom.GetTotalNumHs() - 1
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(hs)
    capture = hit[-1]
    if shift:
        capture, middle, donor = hit
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        consumed = graph.GetBondBetweenAtoms(capture, middle)
        consumed.SetBondType(Chem.BondType.SINGLE)
        consumed.SetStereo(Chem.BondStereo.STEREONONE)
        graph.GetBondBetweenAtoms(middle, donor).SetBondType(Chem.BondType.DOUBLE)
        atom = graph.GetAtomWithIdx(capture)
    graph.AddBond(capture, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    atom.SetChiralTag(Chem.ChiralType.values[tag])
    if shift:
        Chem.SetDoubleBondNeighborDirections(graph)
        _geometry(graph, m, middle, donor, shift)
    elif hs == 1:
        # Replay appends Br after the remaining explicit hydrogen.
        atom.InvertChirality()
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    if row.products != (Chem.MolToSmiles(graph),):
        return invalid
    if shift:
        return graph, _KIND, "Allylic H loss, transposed double bond and Br at the opposite terminus."
    return graph, _KIND, "Direct C–H replacement at an allylic or benzylic position."


def _path(m, row):
    graph, kind, note = _endpoint(m, row)
    if graph is None or kind != row.mechanism:
        raise ValueError(note)
    hit, tag = row.changes["radical_capture"]
    return _cycle(m, hit, tag, row.changes.get("allylic_resonance"))
