"""One addition to a conjugated diene, or competing loss from an allylic halide."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._ion_pairs import _DIENE

_REMOTE = "conjugated diene 1,4 bromination"
_LOSS = "allylic halide ionization and elimination"
_ALLYL = Chem.MolFromSmarts("[CH2]=[CH]-[CH]([Cl,Br,I])-[CX4;!H0]")
_ARYL = Chem.MolFromSmarts("[CH2]=[CH]-[CH]=[CH]-[c]")
_INERT = {"", "dcm", "ch2cl2", "dichloromethane", "ccl4"}


def _plain(m):
    return len(Chem.GetMolFrags(m)) == 1 and not any(
        a.GetNumRadicalElectrons() or a.GetFormalCharge() or a.GetAtomMapNum() or a.GetIsotope()
        for a in m.GetAtoms())


def _remote_possible(m, medium):
    if (medium not in _INERT or not _plain(m) or not m.HasSubstructMatch(_DIENE)
            or any(a.GetAtomicNum() != 6 for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return False
    rings = m.GetRingInfo().AtomRings()
    return not rings or (len(rings) == 1 and 5 <= len(rings[0]) <= 7
                         and set(m.GetSubstructMatch(_DIENE)) <= set(rings[0]))


def _hx_comparison(m, key, medium, temperature, rows, notes):
    """Separate site of protonation, proximity of capture and residual alkene stability."""
    if (key not in {"HCl", "HBr"} or medium not in _INERT or not rows or not _plain(m)
            or any(a.GetAtomicNum() != 6 for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return
    direct = "HCl addition" if key == "HCl" else "alkene hydrohalogenation"
    remote = f"conjugated diene 1,4 {key} addition"
    if any(r["template"] not in {direct, remote} for r in rows):
        return
    diene = m.GetSubstructMatch(_DIENE)
    if not diene:
        # Do not compare cumulated double bonds, strained rings or skeletal shifts.
        ends = {i for pair in m.GetSubstructMatches(Chem.MolFromSmarts("C=C")) for i in pair}
        if (len(ends) != 4 or m.GetRingInfo().NumRings() or temperature is not None
                or {r["sites"][1][1] for r in rows} != ends):
            return
        tertiary = {i for i in ends if m.GetAtomWithIdx(i).GetDegree() == 3}
        if len(tertiary) == 1:
            center, = tertiary
            reason = (f"For one ionic addition, protonation giving tertiary C[{center}] is favored "
                      "over primary or secondary cation character at the other sites. "
                      "Assume direct trapping without further addition or cyclization.")
            for r in rows:
                preferred = r["sites"][1][1] == center
                r.update(priority=int(preferred), within=0)
                if preferred:
                    r["selectivity"] = reason
            notes.append(reason)
        return
    if not _remote_possible(m, medium):
        return
    from .planning import _alkene_substitution_score
    adjacent = {(diene[1], diene[0]), (diene[2], diene[3])}
    captures = []
    for r in rows:
        pair = r["sites"][1][1], r["sites"][2][1]
        if r["template"] == remote or pair in adjacent:
            score = _alkene_substitution_score(Chem.MolFromSmiles(r["products"][0]))
            captures.append((r, pair, score))
    if not captures:
        return
    maximum = max(score for _, _, score in captures)
    for r, pair, score in captures:
        local = r["template"] == direct
        r["changes"].update(allylic_capture="1,2" if local else "1,4",
                            kinetic_candidate=local, thermodynamic_candidate=score == maximum)
        r["selectivity"] += (" Adjacent capture is a kinetic candidate." if local else
                             " Remote capture follows allylic delocalization.")
        if score == maximum:
            r["selectivity"] += " Residual alkene substitution is maximal among allylic products."
    notes.append("For end protonation, compare adjacent capture under kinetic control with the most "
                 "substituted remaining alkene under equilibration. A product can meet both criteria. "
                 "These are qualitative comparisons, not measured barriers or free energies.")
    # Cold direct trapping: compare both directions of end protonation. Require
    # a unique tertiary contributor and no comparable distal tertiary center.
    if (temperature is None or not -90 <= temperature <= -50 or m.GetRingInfo().NumRings()
            or sum(m.GetAtomWithIdx(i).GetDegree() == 3 for i in diene) != 1):
        return
    best = [r for r, pair, _ in captures if r["template"] == direct
            and m.GetAtomWithIdx(pair[0]).GetDegree() == 3]
    if len(best) == 1:
        reason = ("Assuming rapid trapping at low temperature, favor adjacent capture at the "
                  "tertiary allylic center. Opposite-end protonation and remote capture can compete.")
        best[0].update(priority=max(r["priority"] for r in rows) + 1, selectivity=reason)
        notes.append(reason)


def _convergent_capture(m, key, medium, temperature, rows, notes):
    """Symmetric cyclodienes: compare protonation sites, not 1,2 vs 1,4 rates."""
    if (key not in {"HCl", "HBr"} or temperature is not None
            or medium not in _INERT | {"ether", "diethylether", "et2o"}
            or len(rows) != 3 or not _remote_possible(m, "")
            or not all(a.IsInRing() for a in m.GetAtoms())):
        return False
    remote = [r for r in rows if r["template"] == f"conjugated diene 1,4 {key} addition"]
    if len(remote) != 1 or sum(r["products"] == remote[0]["products"] for r in rows) != 2:
        return False
    reason = ("Protonation at a diene end forms a resonance-stabilized allylic cation. "
              "Adjacent and remote capture give the same connectivity by ring symmetry.")
    for r in rows:
        preferred = r["products"] == remote[0]["products"]
        r.update(priority=int(preferred), within=0, selectivity=reason if preferred else
                 "Internal protonation would give a secondary cation without allylic stabilization.")
    notes.append(reason + " No preference between the two capture paths is implied.")
    return True


def _aryl_priority(m, medium, temperature, rows, notes):
    """Simple arylbutadienes: distinguish cation stabilization from retained conjugation."""
    if (medium not in _INERT or temperature is not None or not _plain(m)
            or any(a.GetAtomicNum() != 6 for a in m.GetAtoms())
            or sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds()) != 2 or m.GetRingInfo().NumRings() != 1):
        return
    match = m.GetSubstructMatch(_ARYL)
    if not match or not m.GetAtomWithIdx(match[-1]).IsInRingSize(6):
        return
    adjacent = [r for r in rows if r["template"] == "HCl addition"
                and r["sites"] == {1: (0, match[1]), 2: (0, match[0])}]
    if len(adjacent) != 1 or not any(r["template"] == "conjugated diene 1,4 HCl addition"
                                     and r["sites"][1][1] == match[0] for r in rows):
        return
    reason = ("Terminal protonation gives an allylic ion with a benzylic resonance contributor. "
              "Adjacent chloride capture preserves conjugation between the alkene and aryl ring. "
              "Qualitative preference only; no face or ratio assigned.")
    adjacent[0].update(priority=max(r["priority"] for r in rows) + 1, selectivity=reason)
    notes.append(reason)


def _acetate_loss(m, medium, notes):
    site = m.GetSubstructMatch(_ALLYL)
    if (not site or medium not in {"", "acoh", "hoac", "aceticacid"} or not _plain(m)
            or m.GetRingInfo().NumRings() or any(a.GetAtomicNum() != 6 and a.GetIdx() != site[3]
                                                for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return None
    _, _, center, x, beta = site
    graph = Chem.RWMol(m)
    graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
    for i in (center, beta):
        atom = graph.GetAtomWithIdx(i)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    graph.RemoveAtom(x)
    Chem.SanitizeMol(graph)
    anion = f"[{m.GetAtomWithIdx(x).GetSymbol()}-]"
    row = _row(Chem.MolToSmiles(graph), "E1", _LOSS,
               "An allylic cation can lose a beta proton to acetate, extending conjugation.",
               "No new alkene geometry assigned.",
               {"net_inputs": "CC(=O)[O-]", "coproducts": ("CC(=O)O", anion),
                "broken_bonds": [(center, x)], "bond_order_changes": [(center, beta, 1, 2)]})
    row["sites"] = {1: (0, beta), 2: (0, center), 3: (0, x)}
    notes.append("E1 assumes an ionizing acetic acid medium. Acetate capture can compete. Na+ omitted.")
    return row


def _path(m, key, row):
    first = m.GetNumAtoms()
    if key == "Br2" and row.template == _REMOTE:
        a, b, c, d = (row.sites[i][1] for i in range(1, 5))
        if (a, b, c, d) not in m.GetSubstructMatches(_DIENE, uniquify=False):
            raise ValueError("Expected four conjugated carbons.")
        p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("BrBr")), None)
        p.step("Formal bromine transfer to a diene end gives an allylic ion pair",
               ((a, b), (a, first), .35), ((first, first+1), first+1, -.35))
        p.step("Remote bromide capture as the pi bond shifts",
               ((c, d), (b, c), .35), (first+1, (first+1, d), -.35))
        extras = []
    elif key == "NaOAc" and row.template == _LOSS:
        beta, center, x = (row.sites[i][1] for i in range(1, 4))
        if not any(site[2:] == (center, x, beta) for site in m.GetSubstructMatches(_ALLYL)):
            raise ValueError("Expected an allylic halide with an available beta H.")
        p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[O-]C(=O)C")), [beta])
        p.step("Halide departure gives a resonance-stabilized allylic cation", ((center, x), x, .35))
        p.state.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        h = p.hydrogen(beta)
        p.step("Acetate removes a beta proton to form a conjugated diene",
               (first, (first, h), .35), ((beta, h), (center, beta), -.35))
        p.state.GetAtomWithIdx(beta).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        extras = row.changes["coproducts"]
    else:
        raise ValueError("Wrong reagent for allylic capture or elimination.")
    if not p.matches(row.products[0], extras):
        raise ValueError("Allylic replay failed the fragment check.")
    return p.steps
