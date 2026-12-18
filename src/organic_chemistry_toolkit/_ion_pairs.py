"""Isotope tracing in allylic addition and competition after tertiary ionization."""

from rdkit import Chem

from ._base_paths import _reset, _simple
from ._exam_workups import _row

_DIENE = Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=[CX3]")
_TOSYLATE = Chem.MolFromSmarts("[CX4;H0]-O-S(=O)(=O)c1ccc(C)cc1")
_CAPTURE = "acetic acid capture"
_LOSS = "acetic acid elimination"
_ADDITION = "conjugated diene DCl addition"


def _register(add):
    add("DCl|deuterium chloride", "labeled electrophilic addition",
        "D adds at a diene end, leaving an allylic cation. Chloride can trap either end.",
        "One equivalent on an acyclic or 5–7 membered monocyclic hydrocarbon 1,3-diene. No isotope exchange, "
        "rearrangement, solvent trapping, stereochemical assignment or kinetic ranking.",
        "C=CC=C", _ADDITION)
    add("HOAc|AcOH|CH3COOH|acetic acid", "acetolysis",
        "After ionization, solvent capture competes with loss of a neighboring proton.",
        "Simple acyclic tertiary bromides, iodides or tosylates in acetic acid. Only the "
        "original cation site is modeled. Rearrangement, remote allylic capture and "
        "the overall substitution/elimination preference remain unresolved.",
        "CC(C)(Br)CC", _CAPTURE, _LOSS)


def _diene(m, medium, notes):
    if (medium not in {"", "dcm", "ch2cl2", "dichloromethane"} or not _simple(m, [])
            or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return []
    rows = {}
    for a, b, c, d in m.GetSubstructMatches(_DIENE, uniquify=False):
        if m.GetRingInfo().NumRings() and not (
                m.GetRingInfo().NumRings() == 1 and any(len(ring) in (5, 6, 7)
                and {a, b, c, d} <= set(ring) for ring in m.GetRingInfo().AtomRings())):
            continue
        for end in (b, d):
            graph = Chem.RWMol(m)
            edits = [(a, b, 2, 1)]
            if end == d:
                edits.extend([(c, d, 2, 1), (b, c, 1, 2)])
            for i, j, _, order in edits:
                bond = graph.GetBondBetweenAtoms(i, j)
                bond.SetStereo(Chem.BondStereo.STEREONONE)
                bond.SetBondType(Chem.BondType.values[order])
            label = Chem.Atom(1)
            label.SetIsotope(2)
            graph.AddBond(a, graph.AddAtom(label), Chem.BondType.SINGLE)
            graph.AddBond(end, graph.AddAtom(Chem.Atom(17)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
            product = Chem.MolToSmiles(graph)
            mode = "1,2" if end == b else "1,4"
            row = _row(product, mode + " addition", _ADDITION,
                       f"D stays at C[{a}]. Chloride traps C[{end}] for {mode} addition.",
                       "New faces and any new alkene geometry are unresolved.",
                       dict(formed_bonds=[(a, "D"), (end, "Cl")], bond_order_changes=edits))
            row["sites"] = {i: (0, site) for i, site in enumerate((a, b, c, d), 1)}
            rows.setdefault((mode, product), row)
    if rows:
        notes.append("The allylic charge is delocalized. Resonance drawings are not separate intermediates.")
    return list(rows.values())


def _acetolysis(m, medium, notes):
    if (medium not in {"", "hoac", "acoh", "ch3cooh", "aceticacid"}
            or any(a.GetAtomMapNum() for a in m.GetAtoms())):
        return []
    hit = m.GetSubstructMatch(_TOSYLATE) or m.GetSubstructMatch(Chem.MolFromSmarts("[CX4;H0][Br,I]"))
    if not hit or not _simple(m, [m.GetAtomWithIdx(i).GetAtomicNum() for i in hit[1:]
                                 if m.GetAtomWithIdx(i).GetAtomicNum() != 6]):
        return []
    center, leaving = hit[:2]
    if any(a.IsInRing() and a.GetIdx() not in hit[1:] for a in m.GetAtoms()):
        return []
    unsat = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE
             and b.GetBeginAtomIdx() not in hit[1:] and b.GetEndAtomIdx() not in hit[1:]]
    if unsat and (len(unsat) != 1 or unsat[0].GetBondType() != Chem.BondType.DOUBLE
                  or not any(m.GetBondBetweenAtoms(center, i) for i in
                             (unsat[0].GetBeginAtomIdx(), unsat[0].GetEndAtomIdx()))):
        return []
    ion = Chem.RWMol(m)
    ion.RemoveBond(center, leaving)
    _reset(ion, center)
    ion.GetAtomWithIdx(leaving).SetFormalCharge(-1)
    rows = {}
    for beta in [None] + [n.GetIdx() for n in ion.GetAtomWithIdx(center).GetNeighbors()
                          if n.GetTotalNumHs() and n.GetHybridization() == Chem.HybridizationType.SP3]:
        graph = Chem.RWMol(ion)
        changes = {"broken_bonds": [(center, leaving)]}
        if beta is None:
            graph = Chem.RWMol(Chem.CombineMols(graph, Chem.MolFromSmiles("OC(C)=O")))
            graph.AddBond(center, m.GetNumAtoms(), Chem.BondType.SINGLE)
            changes["formed_bonds"] = [(center, "OAc")]
            reason = "Acetic acid traps the cation. Deprotonation leaves an acetate ester."
        else:
            _reset(graph, beta)
            graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
            changes["broken_bonds"].append((beta, "H"))
            changes["bond_order_changes"] = [(center, beta, 1, 2)]
            reason = f"Loss of H from C[{beta}] gives an alkene without requiring anti alignment."
        Chem.SanitizeMol(graph)
        product, anion = sorted(Chem.GetMolFrags(graph, asMols=True), key=Chem.GetFormalCharge, reverse=True)
        changes["anion"] = Chem.MolToSmiles(anion)
        s = Chem.MolToSmiles(product)
        row = _row(s, "SN1" if beta is None else "E1", _CAPTURE if beta is None else _LOSS,
                   reason, "Planar cation; no facial or new E/Z assignment.", changes)
        row["sites"] = {1: (0, center), 2: (0, leaving)}
        if beta is not None:
            row["sites"][3] = (0, beta)
            if not unsat:
                row["within"] = m.GetAtomWithIdx(beta).GetDegree()
        rows.setdefault(s, row)
    notes.append("Replay retains the leaving anion and uses acetic acid as a proton shuttle.")
    return list(rows.values())


def _path(m, key, row):
    from ._carbonyl_flow import _Replay

    start = m.GetNumAtoms()
    sites = {i: j for i, (_, j) in row.sites.items()}
    if key == "DCl":
        a, b, c, d = (sites[i] for i in range(1, 5))
        if (row.mechanism not in {"1,2 addition", "1,4 addition"}
                or (a, b, c, d) not in m.GetSubstructMatches(_DIENE, uniquify=False)):
            raise ValueError("Diene path does not match the input.")
        path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[2H]Cl")), None)
        path.step("Transfer D to the diene end and form an allylic cation",
                  ((a, b), (a, start), 0.35), ((start, start+1), start+1, -0.35))
        if row.mechanism == "1,2 addition":
            path.step("Capture the adjacent site with chloride", (start+1, (start+1, b), 0.35))
        else:
            path.step("Capture the remote site as the pi bond shifts",
                      ((c, d), (b, c), 0.35), (start+1, (start+1, d), -0.35))
        extras = []
    else:
        center, leaving = sites[1], sites[2]
        beta = sites.get(3)
        if (row.template, row.mechanism) != ((_CAPTURE, "SN1") if beta is None else (_LOSS, "E1")):
            raise ValueError("Acetolysis mechanism disagrees with the selected sites.")
        solvent = Chem.MolFromSmiles("OC(C)=O.OC(C)=O" if beta is None else "OC(C)=O")
        path = _Replay(Chem.CombineMols(m, solvent), [start if beta is None else beta])
        path.step("Ionize at the tertiary carbon", ((center, leaving), leaving, 0.35))
        path.state.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if beta is None:
            path.step("Trap the cation with acetic acid", (start, (start, center), 0.35))
            path.proton("Transfer the ester proton to solvent", start, start+7)
        else:
            h = path.hydrogen(beta)
            path.step("Transfer a beta proton to solvent and form the alkene",
                      (start+3, (start+3, h), 0.35), ((beta, h), (center, beta), -0.35))
            path.state.GetAtomWithIdx(beta).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        extras = [row.changes["anion"], Chem.CanonSmiles("OC(C)=[OH+]")]
    if len(row.products) != 1 or not path.matches(row.products[0], extras):
        raise ValueError("Unexpected ion-pair endpoint or fragment inventory.")
    return path.steps
