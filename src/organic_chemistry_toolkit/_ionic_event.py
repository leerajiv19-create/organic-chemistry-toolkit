"""One electron-pair event with an explicitly charged reactant."""

from rdkit import Chem

from ._carbon_substitution import _invert
from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_HYDRIDE = "tetrahydridoaluminate"
_LAH_FIRST = "LiAlH4 (first addition)"
_ESTER_SITE = Chem.MolFromSmarts("[CX4]-[CX3](=[OX1])-[OX2]-[CX4]")
_ETHYNYL = "ethynyl anion"
_BROMIDE = "bromide ion"
_HYDROXIDE = "hydroxide (first addition)"
_HYDRONIUM = "H3O+ (first protonation)"
_ENOL_FIRST = "enol protonation (first step)"
_BRIDGE = Chem.MolFromSmarts("[CX4]1[Br+,Cl+;D2][CX4]1")
_ACTIVATED = Chem.MolFromSmarts("[CX4;H1,H2,H3]-[OH+]-[P;D3]([Br])[Br]")
_DONORS = {
    _ENOL_FIRST: ("[OH3+]", "CC=CO", "hydronium"),
    _LAH_FIRST: ("[AlH4-].[Li+]", "O=C1OCCC1", "Al–H"),
    _HYDRONIUM: ("[OH3+]", "CCOC(C)=O", "hydronium"),
    _HYDROXIDE: ("[OH-]", "CCOC(C)=O", "hydroxide oxygen"),
    _HYDRIDE: ("[AlH4-]", "C[NH+]=C1CCCC1", "Al–H"),
    _ETHYNYL: ("[C-]#C", "C[O+](C)C", "acetylide carbon"),
    _BROMIDE: ("[Br-]", "CC[OH+]P(Br)Br", "bromide"),
    "H2O": ("O", "C[CH+]CC", "water oxygen"),
    "MeOH": ("OC", "C[CH+]CC", "methanol oxygen"),
    "EtOH": ("OCC", "CC[SH2+]", "ethanol oxygen"),
    "HOAc": ("O=C(C)O", "C[CH+]CC", "acid carbonyl oxygen"),
}
_PATTERNS = {
    "capture": "[C+;X3]",
    "addition": "[C;X3]=[N+;X3]",
    "proton": "[S+,O+;H1,H2;X3]",
    "displace": "[CH3]-[O+;H0;X3]",
}
_SITES = {k: Chem.MolFromSmarts(v) for k, v in _PATTERNS.items()}
_KINDS = {"capture": "cation capture", "addition": "nucleophilic addition",
          "enol": "proton transfer",
          "aluminate": "nucleophilic addition",
          "activate": "proton transfer",
          "ester": "nucleophilic addition",
          "bridge": "halonium opening", "activated": "SN2",
          "proton": "proton transfer", "displace": "SN2"}


def _register(add):
    add(_ENOL_FIRST, "proton transfer", "Protonate enol carbon and draw the O-protonated carbonyl.",
        "One isolated enol. Stop before water removes the oxygen proton.",
        _DONORS[_ENOL_FIRST][1], "single ionic event")
    add(_LAH_FIRST + "|LiAlH4 (first step)|LAH (first step)", "nucleophilic addition",
        "Transfer one hydride to the ester carbon and bind the former carbonyl oxygen to aluminum.",
        "One saturated ester or lactone; formal lithium alkoxyaluminate before collapse or workup.",
        _DONORS[_LAH_FIRST][1], "single ionic event")
    add(_HYDRONIUM + "|H3O+ (first step)|ester carbonyl protonation", "proton transfer",
        "Protonate the ester or amide carbonyl oxygen, forming water.",
        "Stop before water attack. For the hydrolysis endpoint use H2O/H+.",
        _DONORS[_HYDRONIUM][1], "single ionic event")
    add(_HYDROXIDE, "nucleophilic addition", "Hydroxide attacks the ester carbonyl.",
        "First tetrahedral intermediate only. Use NaOH/H2O (excess) for complete saponification.",
        _DONORS[_HYDROXIDE][1], "single ionic event")
    add(_BROMIDE + "|Br-|bromide anion", "SN2", "Bromide displaces the activated oxygen group.",
        "One displacement on a protonated dibromophosphite ester; no additional workup.",
        _DONORS[_BROMIDE][1], "single ionic event")
    for key in (_HYDRIDE, _ETHYNYL):
        _, example, source = _DONORS[key]
        add(key, "ionic transfer", f"Use the {source} pair to attack the electrophilic carbon.",
            "One formal event on a simple cation, before any workup. No counterion or solvent coordination.",
            example, "single ionic event")


def _site(m, key):
    if (key not in _DONORS or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   for a in m.GetAtoms())):
        return None
    if key == _ENOL_FIRST:
        from . import _carbonyl_tautomer as tautomer
        if site := tautomer._site(m, tautomer._ENOL):
            return "enol", site[::-1]
        return
    if key == _LAH_FIRST:
        site = m.GetSubstructMatch(_ESTER_SITE)
        if (site
                and all(not a.GetFormalCharge() and (a.GetAtomicNum() == 6 or a.GetIdx() in site[2:4])
                        for a in m.GetAtoms())
                and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
            return "aluminate", site[1:3]
        return
    if key in {_HYDROXIDE, _HYDRONIUM}:
        from ._ester_hydrolysis import _sites
        sites = _sites(m)
        if key == _HYDRONIUM:
            amide = m.GetSubstructMatch(Chem.MolFromSmarts("[#6][CX3](=O)[NX3;+0]"))
            if (amide and all(a.GetIdx() in amide or a.GetAtomicNum() == 6 for a in m.GetAtoms())
                    and not any(a.GetFormalCharge() for a in m.GetAtoms())
                    and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
                return "activate", (amide[2],)
            return ("activate", (sites[0][1],)) if len(sites) == 1 else None
        return ("ester", sites[0][:2]) if len(sites) == 1 else None
    charged = [a for a in m.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 1 or charged[0].GetFormalCharge() != 1:
        return None
    center = charged[0]
    if key == _BROMIDE:
        hit = m.GetSubstructMatch(_ACTIVATED)
        if hit and all(a.GetIdx() in hit or a.GetAtomicNum() == 6 for a in m.GetAtoms()):
            return "activated", hit[:2]
        return None
    if (key in {"H2O", "MeOH", "EtOH"} and (bridge := m.GetSubstructMatch(_BRIDGE))
            and all(a.GetAtomicNum() == 6 or a.GetIdx() == bridge[1] for a in m.GetAtoms())
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
        return "bridge", bridge
    # A solvent molecule can take H from a protonated halohydrin or
    # haloether. The carbon-bound halogen remains on the adjacent carbon.
    if (center.GetAtomicNum() == 8 and center.GetTotalNumHs() and key in {"H2O", "MeOH", "EtOH"}
            and m.HasSubstructMatch(Chem.MolFromSmarts("[O+;X3]-[CX4]-[CX4]-[Br,Cl]"))
            and sum(a.GetAtomicNum() != 6 for a in m.GetAtoms()) == 2
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
        return "proton", (center.GetIdx(),)
    if any(a.GetAtomicNum() != 6 and a.GetIdx() != center.GetIdx() for a in m.GetAtoms()):
        return None
    anion = key in {_HYDRIDE, _ETHYNYL}
    for mode, query in _SITES.items():
        hits = m.GetSubstructMatches(query)
        if not hits:
            continue
        if (mode == "addition" and not anion) or (mode == "proton" and (anion or key == "HOAc")):
            continue
        if mode == "displace" and (key != _ETHYNYL or len(hits) != 3):
            continue
        if any(b.GetBondType() != Chem.BondType.SINGLE and not (
                mode == "addition" and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} == set(hits[0]))
               for b in m.GetBonds()):
            return None
        return mode, hits[0]
    return None


def _flow(m, key, mode, hit):
    n = m.GetNumAtoms()
    feed, _, source = _DONORS[key]
    first = hit[0]
    expose = [n] if key in {_HYDRIDE, _HYDRONIUM, _LAH_FIRST, _ENOL_FIRST} else [first] if mode == "proton" else []
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(feed)), expose or None)
    if mode == "enol":
        p.enol_to_carbonyl(*hit[::-1], n, first_only=True)
    elif mode == "aluminate":
        h = p.hydrogen(n)
        p.step("Al–H supplies hydride to carbon; the carbonyl π pair forms O–Al",
               ((n, h), (h, first), .35), ((first, hit[1]), (hit[1], n), -.35))
    elif mode == "activate":
        p.proton("Hydronium protonates the carbonyl oxygen before water attack", n, first)
    elif mode == "proton":
        p.proton("Oxygen accepts H; the bond pair returns to the positive heteroatom", first, n)
    else:
        donor = p.hydrogen(n) if key == _HYDRIDE else n
        moves = [((n, donor) if key == _HYDRIDE else donor, (donor, first), .35)]
        title = f"The {source} pair bonds to C[{first}]"
        if key == "HOAc":
            moves.extend([((n, n+1), n, -.35), (n+3, (n+1, n+3), .35)])
            title += "; show the resonance contributor with a protonated carbonyl"
        if mode in {"addition", "ester"}:
            moves.append(((first, hit[1]), hit[1], -.35))
            title += ("; the C=O pi pair moves to oxygen" if mode == "ester" else
                      "; the C=N pi pair returns to nitrogen")
        elif mode in {"bridge", "activated"}:
            moves.append(((first, hit[1]), hit[1], -.35))
            title += "; backside attack opens the bridge" if mode == "bridge" else "; the C–O pair returns to oxygen"
        elif mode == "displace":
            moves.append(((first, hit[1]), hit[1], -.35))
            title += "; the C–O pair leaves with the ether"
        p.step(title, *moves)
        if mode in {"bridge", "activated"}:
            _invert(m, p.state, first, hit[1])
    return p


def _predict(m, key, medium, temperature, notes, faces):
    site = _site(m, key)
    if not site:
        return [] if key in {_HYDRIDE, _ETHYNYL, _BROMIDE, _HYDROXIDE, _HYDRONIUM, _LAH_FIRST, _ENOL_FIRST} else None
    if medium or temperature is not None:
        notes.append("The single-event model requires no separate medium or temperature.")
        return []
    mode, hit = site
    if mode in {"activated", "bridge"}:
        return _backside(m, key, mode, hit, notes)
    p = _flow(m, key, mode, hit)
    extras = ("[AlH3]",) if key == _HYDRIDE else ()
    notes.append("One formal event on the supplied ion. No further proton transfer, rearrangement, "
                 "equilibrium preference or workup inferred.")
    if mode == "enol":
        notes.append("H+ is carried by hydronium. The protonated carbonyl and the C⁺–OH drawing "
                     "are resonance contributors of one intermediate, not consecutive steps.")
    if mode == "ester":
        notes.append("Assuming the first addition only. The ester C–O bond remains intact. "
                      "For collapse and proton transfer use NaOH/H2O (excess).")
    if mode == "aluminate":
        notes.append("Stop at the tetrahedral intermediate. O–Al coordination is grouped with delivery "
                     "for formal bookkeeping; Li+ remains separate. No collapse or second reduction yet.")
    if key == "HOAc":
        notes.append("Carbonyl oxygen capture gives a resonance-stabilized protonated ester. "
                     "The acid H stays on its original oxygen; the extra arrows show resonance, not another step.")
    if mode == "addition" and key == _ETHYNYL and m.GetAtomWithIdx(hit[1]).GetTotalNumHs():
        notes.append("An N–H proton can quench acetylide; addition is conditional.")
    rows = {}
    for tag in (1, 2) if faces and mode in {"capture", "addition", "ester", "aluminate"} else (0,):
        state = Chem.Mol(p.state)
        state.GetAtomWithIdx(hit[0]).SetChiralTag(Chem.ChiralType.values[tag])
        graph = Chem.RemoveHs(state)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        products = Chem.MolToSmiles(graph).split(".")
        for extra in extras:
            products.remove(extra)
        changes = {"ionic_event": (mode, hit, tag), "net_inputs": _DONORS[key][0], "coproducts": extras}
        row = _row(products[0], _KINDS[mode], "single ionic event", p.steps[0][0],
                   "No face preference inferred.", changes)
        row.update(products=tuple(products), sites={i: (0, j) for i, j in enumerate(hit, 1)})
        rows.setdefault(tuple(products), row)
    return list(rows.values())


def _backside(m, key, mode, hit, notes):
    notes.append("Invert the attacked carbon and retain other configurations. Stop before any proton transfer.")
    extras = ("OP(Br)Br",) if mode == "activated" else ()
    rows = {}
    for site in (hit, hit[::-1]) if mode == "bridge" else (hit,):
        path = _flow(m, key, mode, site)
        parts = Chem.MolToSmiles(path.state).split(".")
        for extra in extras:
            parts.remove(extra)
        product, = parts
        changes = {"ionic_event": (mode, site, 0), "net_inputs": _DONORS[key][0], "coproducts": extras}
        row = _row(product, _KINDS[mode], "single ionic event",
                   path.steps[0][0], "Backside attack; no workup.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        if mode == "bridge":
            row["within"] = m.GetAtomWithIdx(site[0]).GetDegree()
            if row["within"] > m.GetAtomWithIdx(site[2]).GetDegree():
                row["selectivity"] += ". Greater cation character at the more substituted end favors capture."
        rows.setdefault(product, row)
    return list(rows.values())


def _endpoint(m, row, key):
    """Rebuild the expected charged fragments directly, without replaying arrows."""
    invalid = None, "", "Incorrect ionic site, inventory or one-step endpoint."
    if not (site := _site(m, key)):
        return invalid
    mode, hit = site
    event = row.changes.get("ionic_event")
    if mode == "bridge" and isinstance(event, tuple) and event[:2] == (mode, hit[::-1]):
        hit = hit[::-1]
        site = mode, hit
    extras = ("OP(Br)Br",) if mode == "activated" else ("[AlH3]",) if key == _HYDRIDE else ()
    feed = _DONORS[key][0]
    if (not isinstance(event, tuple) or len(event) != 3 or event[:2] != site
            or event[2] not in ((0, 1, 2) if mode in {"capture", "addition", "ester", "aluminate"} else (0,))
            or row.template != "single ionic event" or row.changes.get("net_inputs") != feed
            or row.changes.get("coproducts") != extras
            or row.sites != {i: (0, j) for i, j in enumerate(hit, 1)}):
        return invalid
    first, n = hit[0], m.GetNumAtoms()
    g = Chem.RWMol(m if key == _HYDRIDE else Chem.CombineMols(m, Chem.MolFromSmiles(feed)))
    atom = g.GetAtomWithIdx
    atom(hit[1] if mode == "bridge" else hit[-1]).SetFormalCharge(-1 if mode == "ester" else 0)
    if mode in {"addition", "ester", "aluminate"}:
        g.GetBondBetweenAtoms(*hit).SetBondType(Chem.BondType.SINGLE)
        for b in g.GetBonds():
            b.SetBondDir(Chem.BondDir.NONE)
    elif mode in {"displace", "bridge", "activated"}:
        g.RemoveBond(*hit[:2])
    if mode == "enol":
        alpha, c, o = hit
        bond = g.GetBondBetweenAtoms(alpha, c)
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
        atom(alpha).SetNumExplicitHs(m.GetAtomWithIdx(alpha).GetTotalNumHs() + 1)
        atom(o).SetFormalCharge(1)
        atom(o).SetNumExplicitHs(1)
        atom(n).SetFormalCharge(0)
        atom(n).SetNumExplicitHs(2)
    elif mode == "activate":
        atom(first).SetFormalCharge(1)
        atom(first).SetNumExplicitHs(1)
        atom(n).SetFormalCharge(0)
        atom(n).SetNumExplicitHs(2)
    elif key in {_HYDRIDE, _LAH_FIRST}:
        if mode == "aluminate":
            atom(n).SetNumExplicitHs(3)
            g.AddBond(hit[1], n, Chem.BondType.SINGLE)
        atom(first).SetNumExplicitHs(m.GetAtomWithIdx(first).GetTotalNumHs() + 1)
        atom(first).SetNoImplicit(True)
        # Explicit hydride was appended as the last neighbor in the replay.
    else:
        if key == "HOAc":
            g.GetBondBetweenAtoms(n, n+1).SetBondType(Chem.BondType.SINGLE)
            g.GetBondBetweenAtoms(n+1, n+3).SetBondType(Chem.BondType.DOUBLE)
            atom(n+3).SetFormalCharge(1)
        else:
            atom(n).SetFormalCharge(0 if key in {_ETHYNYL, _BROMIDE, _HYDROXIDE} else 1)
        if mode == "proton":
            atom(first).SetNumExplicitHs(m.GetAtomWithIdx(first).GetTotalNumHs() - 1)
            atom(n).SetNumExplicitHs(Chem.MolFromSmiles(feed).GetAtomWithIdx(0).GetTotalNumHs() + 1)
        else:
            g.AddBond(first, n, Chem.BondType.SINGLE)
    if mode in {"bridge", "activated"}:
        # Compare permutations against replacing the departing ligand in place.
        order = [n if a.GetIdx() == hit[1] else a.GetIdx() for a in m.GetAtomWithIdx(first).GetNeighbors()]
        perm = [order.index(a.GetIdx()) for a in atom(first).GetNeighbors()]
        if sum(x > y for i, x in enumerate(perm) for y in perm[i+1:]) % 2 == 0:
            atom(first).InvertChirality()
    else:
        atom(first).SetChiralTag(Chem.ChiralType.values[event[2]])
    Chem.SanitizeMol(g)
    Chem.AssignStereochemistry(g, cleanIt=True, force=True)
    parts = Chem.MolToSmiles(g).split(".")
    if mode == "activated":
        parts.remove(extras[0])
        g = next(x for x in Chem.GetMolFrags(g, asMols=True) if x.HasSubstructMatch(Chem.MolFromSmarts("C")))
    if tuple(parts) != row.products:
        return invalid
    return g, _KINDS[mode], "Checked the immediate ionic endpoint, including coproducts."


def _path(m, row, key):
    target, kind, note = _endpoint(m, row, key)
    if target is None or row.mechanism != kind:
        raise ValueError(note)
    mode, hit, tag = row.changes["ionic_event"]
    p = _flow(m, key, mode, hit)
    if mode not in {"bridge", "activated"}:
        p.state.GetAtomWithIdx(hit[0]).SetChiralTag(Chem.ChiralType.values[tag])
    Chem.AssignStereochemistry(p.state, cleanIt=True, force=True)
    if not p.matches(row.products[0], row.products[1:] + row.changes["coproducts"]):
        raise ValueError("The one-step ionic products disagree with the replay.")
    return p.steps
