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
