"""Local alkyl substitution, alkoxide closure and conditional elimination paths."""

import json

from rdkit import Chem

from ._exam_workups import _row


def _simple(m, elements):
    return (len(Chem.GetMolFrags(m)) == 1
            and sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6) == sorted(elements)
            and not any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                        for a in m.GetAtoms()))


def _product(m):
    Chem.SanitizeMol(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return Chem.MolToSmiles(m)


def _reset(m, i):
    a = m.GetAtomWithIdx(i)
    a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    a.SetNumExplicitHs(0)
    a.SetNoImplicit(False)


def _install(p, x, group):
    """Reuse the halide's slot, then append the alkyl tail of an incoming OR."""
    p.ReplaceAtom(x, Chem.Atom(17 if group == "Cl" else 8))
    if group == "Cl":
        return
    end = x
    for _ in group[1:]:
        carbon = p.AddAtom(Chem.Atom(6))
        p.AddBond(end, carbon, Chem.BondType.SINGLE)
        end = carbon


def _displace(m, chloride):
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4][Br,I]" if chloride else "[CX4][Br,I,Cl]"))
    if len(sites) != 1:
        return []
    alpha, x = sites[0]
    if not _simple(m, [m.GetAtomWithIdx(x).GetAtomicNum()]):
        return []
    # Replacement in the same neighbor slot makes a local tag flip an
    # inversion in space, regardless of the new ligand's CIP priority.
    p = Chem.RWMol(m)
    _install(p, x, "Cl" if chloride else "OCCC")
    p.GetAtomWithIdx(alpha).InvertChirality()
    rx = "halide to chloride" if chloride else "halide to propyl ether"
    row = _row(_product(p), "SN2", rx, "Backside displacement at the halide-bearing carbon.",
               "Spatial inversion if specified; CIP priorities can change.",
               {"broken_bonds": [(alpha, x)], "formed_bonds": [(alpha, "Cl" if chloride else "OPr")]})
    row["sites"] = {1: (0, alpha)}
    order = json.loads(p.GetProp("_smilesAtomOutputOrder"))
    row["_origins"] = [[(0, i) if i != x and i < m.GetNumAtoms() else None for i in order]]
    return [row]


def _eliminate(m, alpha, x, reason, *, fluoride=False, mechanism="E2", assign_anti=False):
    rows = {}
    for atom in m.GetAtomWithIdx(alpha).GetNeighbors():
        if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs() or atom.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        beta = atom.GetIdx()
        p = Chem.RWMol(m)
        for i in (alpha, beta):
            _reset(p, i)
        p.GetBondBetweenAtoms(alpha, beta).SetBondType(Chem.BondType.DOUBLE)
        p.RemoveAtom(x)
        s = _product(p)
        stereo = "Anti beta H required; E/Z unresolved." if mechanism == "E2" else "Planar cation."
        if assign_anti:
            from ._exam_stereo import _anti_alkene
            origins = [(0, i) for i in range(m.GetNumAtoms()) if i != x]
            bond = p.GetBondBetweenAtoms(origins.index((0, beta)), origins.index((0, alpha)))
            variants = _anti_alkene(m, (beta, alpha), p, bond, origins)
            if variants:
                s, = variants
                stereo = ("Both configurations fix the relative sides after anti loss. "
                          "Assign E/Z using the priorities on the new double bond.")
        row = _row(s, mechanism, "dehydrofluorination" if fluoride else "dehydrohalogenation",
                   reason, stereo,
                   {"broken_bonds": [(alpha, x), (beta, "H")], "bond_order_changes": [(alpha, beta, 1, 2)]})
        row["sites"] = {1: (0, beta), 2: (0, alpha)}
        row["within"] = -atom.GetDegree() if fluoride else atom.GetDegree()
        if not fluoride and any(n.GetHybridization() == Chem.HybridizationType.SP2 for n in atom.GetNeighbors()):
            row["within"] += 5
        rows[s] = row
    return list(rows.values())


_VINYL_WORKUP = "NaNH2 then H3O+"
_VINYL_EXCESS = "2 equiv NaNH2 then H3O+"


def _vinyl_halide(m, medium, notes, key):
    """One equivalent of amide; distinguish the actual H/X relationship from E/Z."""
    site = m.GetSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]-[CX3]=!@[CH,CH2]"))
    if not site:
        return None
    x, alpha, beta = site
    if (not _simple(m, [m.GetAtomWithIdx(x).GetAtomicNum()])
            or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or sum(b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
                   for b in m.GetBonds()) != 1):
        return None
    if medium not in {"", "nh3", "nh3(l)", "ammonia", "liquidammonia", "liquidnh3"}:
        return []
    if m.GetAtomWithIdx(beta).GetTotalNumHs() == 2:
        alignment = "anti available"
    elif m.HasSubstructMatch(Chem.MolFromSmarts(r"[Cl,Br,I]/C=C\[#6]"), useChirality=True):
        alignment = "anti"
    elif m.HasSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]/C=C/[#6]"), useChirality=True):
        alignment = "syn"
    else:
        alignment = "unspecified"
    graph = Chem.RWMol(m)
    bond = graph.GetBondBetweenAtoms(alpha, beta)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    bond.SetBondType(Chem.BondType.TRIPLE)
    _reset(graph, beta)
    graph.RemoveAtom(x)
    product = _product(graph)
    reason = ("Amide removes the neighboring vinylic H. Its bond pair forms the second π bond "
              "as halide leaves. Ordinary backside SN2 at an sp² carbon is disfavored.")
    notes.clear()
    notes.append("One elimination in liquid ammonia. Sodium is omitted. Anti alignment is generally "
                 "preferred, but the starting double bond fixes the available geometry.")
    if alignment == "syn":
        notes.append("The C=C cannot rotate to put H opposite halogen. A syn elimination is a "
                     "conditional possibility, not evidence for a fast or concerted reaction.")
    elif alignment == "unspecified":
        notes.append("The drawing does not determine whether H and halogen are anti or syn.")
    terminal = m.GetAtomWithIdx(alpha).GetTotalNumHs() == 1 or m.GetAtomWithIdx(beta).GetTotalNumHs() == 2
    halide = f"[{m.GetAtomWithIdx(x).GetSymbol()}-]"
    if key == _VINYL_EXCESS:
        if not terminal:
            notes.append("This two-equivalent model requires a terminal alkyne after elimination.")
            return []
        notes.append("The second equivalent removes a terminal alkyne proton. Hydronium is reserved "
                     "for later reprotonation. Further neutralization of ammonia is not shown.")
        inputs, extras = "[NH2-].[NH2-].[OH3+]", ("N", "N", "O", halide)
    elif key == _VINYL_WORKUP:
        notes.append("Illustrating one equivalent of amide. Acid is added later; it protonates ammonia. "
                     "The input does not specify excess base.")
        inputs, extras = "[NH2-].[OH3+]", ("[NH4+]", "O", halide)
    else:
        inputs, extras = "[NH2-]", ("N", halide)
    if terminal and key != _VINYL_EXCESS:
        notes.append("With excess amide the terminal alkyne can lose another proton. "
                     "Recovering neutral alkyne then requires a separate protonating workup.")
    changes = dict(vinyl_elimination=site, alignment=alignment, net_inputs=inputs, coproducts=extras)
    row = _row(product, "vinylic elimination", "vinyl halide to alkyne", reason,
               f"Vinylic H and halogen: {alignment}. The alkyne has no E/Z label.", changes)
    row["sites"] = {1: (0, beta), 2: (0, alpha), 3: (0, x)}
    return [row]


def _vinyl_path(m, key, row):
    from ._carbonyl_flow import _Replay

    x, alpha, beta = row.changes["vinyl_elimination"]
    n = m.GetNumAtoms()
    expose = [beta]
    if key == _VINYL_EXCESS:
        terminal = alpha if m.GetAtomWithIdx(alpha).GetTotalNumHs() else beta
        expose = sorted({beta, terminal}) + [n + 2]
    elif key == _VINYL_WORKUP:
        expose.append(n + 1)
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(row.changes["net_inputs"])), expose)
    h = path.hydrogen(beta)
    path.step("Formal vinylic elimination: remove H, form C≡C and expel halide",
              (n, (n, h), .35), ((beta, h), (beta, alpha), -.35), ((alpha, x), x, .35))
    if key == _VINYL_EXCESS:
        path.proton("A second amide removes the terminal proton to give acetylide", terminal, n + 1)
        path.proton("Acid workup restores the terminal alkyne", n + 2, terminal)
    elif key == _VINYL_WORKUP:
        path.proton("Acid workup traps the ammonia from elimination", n + 1, n)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Vinylic elimination does not reproduce the complete endpoint.")
    return path.steps


def _halo_ketone(m, medium, notes):
    """Conditional anti elimination, including the competing nonconjugated site."""
    match = m.GetSubstructMatch(Chem.MolFromSmarts("[CH]([Cl,Br,I])-[CH,CH2]-C(=O)[CX4]"))
    if not match:
        return None
    center, x, conjugating = match[:3]
    if (not _simple(m, [8, m.GetAtomWithIdx(x).GetAtomicNum()]) or m.GetRingInfo().NumRings()
            or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return None
    if medium not in {"", "nh3", "nh3(l)", "ammonia", "liquidammonia", "liquidnh3"}:
        return []
    notes.append("Conditional on direct anti E2 in liquid ammonia. Enolate formation, "
                 "epimerization and stepwise elimination can change the outcome.")
    rows = _eliminate(m, center, x, "Remove an anti hydrogen as halide leaves.", assign_anti=True)
    for row in rows:
        beta = row["sites"][1][1]
        enone = beta == conjugating
        row["changes"]["conjugated_enone"] = enone
        row["within"] = int(enone)
        row["selectivity"] += (" This hydrogen is next to the ketone and gives a conjugated enone."
                               if enone else " This alternative gives an isolated alkene.")
    return rows


def _hydroxide(m, medium, notes):
    """Conditional E2 scope outside the shared halide template."""
    site = m.GetSubstructMatch(Chem.MolFromSmarts("[CH;X4;!R]F"))
    if (site and _simple(m, [9]) and not m.GetRingInfo().NumRings()
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
        if medium in {"water", "h2o", "aqueous"}:
            notes.append("No ordinary aqueous displacement expected for an alkyl fluoride.")
            return []
        reason = ("Conditional on E2: poor fluoride departure increases carbanion character; "
                  "the less substituted beta site is favored. Conversion is uncertain.")
        notes.append(reason)
        return _eliminate(m, *site, reason, fluoride=True)
    site = m.GetSubstructMatch(Chem.MolFromSmarts("[CH;R]([Br,Cl,I])([CH2;R])[CH2;R]-[CH;R]=[CH;R]"))
    if (site and _simple(m, [m.GetAtomWithIdx(site[1]).GetAtomicNum()])
            and m.GetRingInfo().NumRings() == 1 and m.GetNumAtoms() in (7, 8)
            and m.GetAtomWithIdx(site[0]).IsInRingSize(m.GetNumAtoms() - 1)
            and len(m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) == 1):
        reason = ("Flexible cycloalkene with two beta methylenes. Elimination next to the existing "
                  "double bond gives a conjugated diene; no absolute rate is inferred.")
        notes.append(reason)
        return _eliminate(m, *site[:2], reason)
    return None


def _haloalcohol(m, medium, notes):
    site = m.GetSubstructMatch(Chem.MolFromSmarts("[CH2,CH][Br,I]"))
    alcohol = m.GetSubstructMatch(Chem.MolFromSmarts("[OH]-[CX4]"))
    if not site or not alcohol:
        return None
    alpha, x = site
    o = alcohol[0]
    if (medium not in {"", "thf", "ether", "nh3", "liquidammonia"}
            or not _simple(m, [8, m.GetAtomWithIdx(x).GetAtomicNum()]) or m.GetRingInfo().NumRings()
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())
            or len(Chem.GetShortestPath(m, o, alpha)) not in (5, 6)):
        return []
    notes.append("Amide first deprotonates the alcohol. Neutral workup is assumed.")
    if any(n.GetDegree() == 4 for n in m.GetAtomWithIdx(alpha).GetNeighbors()):
        reason = "A neighboring quaternary carbon crowds backside attack. Consider anti elimination."
        return _eliminate(m, alpha, x, reason)
    if m.GetAtomWithIdx(alpha).GetTotalNumHs() != 2:
        notes.append("Secondary closure versus elimination is unresolved.")
        return []
    p = Chem.RWMol(m)
    _reset(p, o)
    p.AddBond(o, alpha, Chem.BondType.SINGLE)
    p.RemoveAtom(x)
    row = _row(_product(p), "intramolecular SN2", "alkoxide ring closure",
               "Intramolecular backside attack on a primary carbon forms a five- or six-membered ether.",
               "No stereocenter at the attacked methylene.",
               {"formed_bonds": [(o, alpha)], "broken_bonds": [(alpha, x), (o, "H")]})
    row["sites"] = {1: (0, o), 5: (0, alpha)}
    return [row]


def _ring_capture(m, key, medium, notes):
    """Ionization next to a tertiary CH in a saturated monocyclic halide."""
    if key == "NaCl" and medium not in {"methanol", "meoh", "ch3oh"}:
        return None
    if key in {"MeOH", "EtOH"} and medium not in {"", key.lower(), "methanol" if key == "MeOH" else "ethanol"}:
        return None
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH;R]([Br,I])-[CH;R](-[C;!R])"))
    if len(sites) != 1:
        return None
    alpha, x, donor, _ = sites[0]
    if (not _simple(m, [m.GetAtomWithIdx(x).GetAtomicNum()]) or m.GetRingInfo().NumRings() != 1
            or not any(m.GetAtomWithIdx(alpha).IsInRingSize(i) for i in (5, 6, 7))
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    notes.append("Conditional on ionization: a 1,2 hydride shift gives a tertiary cation. "
                 "Compare shifted capture with initial-cation E1. Direct capture may also compete.")
    rows = _eliminate(m, alpha, x, "Beta H loss gives the more substituted alkene preferentially within E1.",
                      mechanism="E1")
    groups = {"NaCl": ("Cl", "OC"), "MeOH": ("OC",), "EtOH": ("OCC",)}
    for group in groups[key]:
        p = Chem.RWMol(m)
        for i in (alpha, donor):
            _reset(p, i)
        p.RemoveBond(alpha, x)
        _install(p, x, group)
        p.AddBond(donor, x, Chem.BondType.SINGLE)
        row = _row(_product(p), "SN1", "cyclic hydride shift capture",
                   "Capture after migration of H to the initial cation.", "Planar cation; no face preference.",
                   {"broken_bonds": [(alpha, x), (donor, "H")],
                    "formed_bonds": [(alpha, "H"), (donor, group)]})
        row["sites"] = {1: (0, alpha), 2: (0, donor)}
        rows.append(row)
    return rows
