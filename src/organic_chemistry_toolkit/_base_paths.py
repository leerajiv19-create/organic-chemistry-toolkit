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
    changes = {"vinyl_elimination": site, "alignment": alignment, "net_inputs": inputs, "coproducts": extras}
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


def _hot_deoxygenation(m, medium, temperature, notes):
    """Combine carbonyl deoxygenation with loss of HX at a tertiary ring halide."""
    if temperature is not None and temperature < 100:
        notes.append("Insufficient heating assumed for complete Wolff-Kishner reduction.")
        return []
    match = m.GetSubstructMatch(Chem.MolFromSmarts("[C;R;H0](=O)-[CH2;R]-[C;R;H0]([Br,I])-[CH3]"))
    if not match:
        return None
    carbon, oxygen, _, center, x, _ = match
    rings = m.GetRingInfo().AtomRings()
    if (not _simple(m, [8, m.GetAtomWithIdx(x).GetAtomicNum()])
            or len(rings) != 1 or len(rings[0]) not in (5, 6, 7)
            or any(a.GetTotalNumHs() != 2 for a in m.GetAtoms()
                   if a.GetIdx() in rings[0] and a.GetIdx() not in (carbon, center))
            or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or medium not in {"", "ethyleneglycol", "diethyleneglycol"}
            or temperature is not None and temperature < 100):
        notes.append("Hot hydroxide can also eliminate HX; a halide-retaining product is uncertain.")
        return []
    notes.append("Assume complete hydrazone reduction and HX elimination under hot KOH. "
                 "The net model does not determine their order or exclude reaction of an enone with hydrazine.")
    rows = {}
    for step in _eliminate(m, center, x, "Hot hydroxide removes a neighboring H."):
        beta = step["sites"][1][1]
        graph = Chem.RWMol(Chem.MolFromSmiles(step["products"][0]))
        c, o = graph.GetSubstructMatch(Chem.MolFromSmarts("C=O"))
        _reset(graph, c)
        graph.RemoveAtom(o)
        result = _product(graph)
        changes = {"hot_elimination": step["products"][0], "net_inputs": "NN.[OH-]",
                   "coproducts": ("O", "O", "N#N", f"[{m.GetAtomWithIdx(x).GetSymbol()}-]")}
        row = _row(result, "deoxygenation and elimination", "hot halo ketone reduction",
                   "Compare loss of a ring hydrogen with loss of a methyl hydrogen.",
                   "The halide-bearing center becomes planar.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate((carbon, oxygen, center, x, beta), 1)}
        row["within"] = int(beta in rings[0])
        rows[result] = row
    return list(rows.values())


def _hot_endpoint(m, row):
    from rdkit.Chem import rdChemReactions

    invalid = None, "", "Inconsistent reduction, halide loss or coproduct inventory."
    rule = rdChemReactions.ReactionFromSmarts(
        "([C;R:1]=[O:2].[C;R:3]([Br,I:4])-[CH2,CH3:5])"
        ">>([CH2:1].[C:3]=[C:5]).[OH2:2].[*-:4]")
    for graph, water, halide in rule.RunReactants((m,)):
        sites = {a.GetIntProp("old_mapno"): (0, a.GetIntProp("react_atom_idx"))
                 for part in (graph, water, halide) for a in part.GetAtoms() if a.HasProp("old_mapno")}
        if sites != row.sites:
            continue
        if (row.changes.get("net_inputs") != "NN.[OH-]" or
                row.changes.get("coproducts") != ("O", "O", "N#N", Chem.MolToSmiles(halide))):
            return invalid
        Chem.SanitizeMol(graph)
        return graph, row.mechanism, "Checked loss of oxygen and HX, alkene position and net fragments."
    return invalid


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


def _ring_capture(m, key, medium, notes, *, enumerate_faces=False):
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
        for center in (alpha, donor):
            p = Chem.RWMol(m)
            _reset(p, alpha)
            _install(p, x, group)
            changes = {"broken_bonds": [(alpha, x)], "formed_bonds": [(center, group)]}
            name, reason = "cyclic direct capture", "Capture before rearrangement."
            if center == donor:
                _reset(p, donor)
                p.RemoveBond(alpha, x)
                p.AddBond(donor, x, Chem.BondType.SINGLE)
                changes["broken_bonds"].append((donor, "H"))
                changes["formed_bonds"].append((alpha, "H"))
                name, reason = "cyclic hydride shift capture", "Capture after migration of H to the initial cation."
            products = {_product(p): Chem.ChiralType.CHI_UNSPECIFIED}
            if enumerate_faces and any(s.centeredOn == center and s.type == Chem.StereoType.Atom_Tetrahedral
                                       for s in Chem.FindPotentialStereo(p)):
                products.clear()
                for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    p.GetAtomWithIdx(center).SetChiralTag(tag)
                    # The replay appends the incoming ligand last. For direct
                    # capture move the reused halide slot to that position.
                    face = Chem.Atom(p.GetAtomWithIdx(center))
                    order = [n.GetIdx() for n in p.GetAtomWithIdx(center).GetNeighbors()]
                    if (len(order) - 1 - order.index(x)) % 2:
                        face.InvertChirality()
                    products[_product(p)] = face.GetChiralTag()
            for smiles in sorted(products):
                row = _row(smiles, "SN1", name, reason, "Planar cation; no face preference.",
                           {**changes, "ring_face": int(products[smiles])})
                row["sites"] = {1: (0, alpha), 2: (0, center)}
                rows.append(row)
    return rows
