"""Balanced carbonyl replays. Hydronium represents an acid proton shuttle;
in Grignard ledgers it is reserved for the separate aqueous workup.
"""

from rdkit import Chem

from ._imine_flow import _chain
from ._site_reasoning import _GRIGNARD, _ORGANOLITHIUM


class _Replay:
    def __init__(self, state, expose):
        self.state = Chem.AddHs(state, onlyOnAtoms=expose) if expose is not None else Chem.Mol(state)
        for atom in self.state.GetAtoms():
            atom.SetNumExplicitHs(atom.GetTotalNumHs())
            atom.SetNoImplicit(True)
        self.state.UpdatePropertyCache()
        self.steps = []

    def step(self, title, *moves):
        from .electron_flow import _transfer

        result = _transfer(self.state, moves)
        self.steps.append((title, self.state, moves, result))
        self.state = result

    def hydrogen(self, donor):
        return next(n.GetIdx() for n in self.state.GetAtomWithIdx(donor).GetNeighbors()
                    if n.GetAtomicNum() == 1)

    def proton(self, title, donor, base):
        h = self.hydrogen(donor)
        self.step(title, (base, (base, h), 0.35), ((donor, h), donor, -0.35))

    def enol_to_carbonyl(self, oxygen, c, alpha, acid, *, first_only=False):
        """Protonate carbon, optionally returning the OH proton to the shuttle."""
        h = self.hydrogen(acid)
        self.step("Enol tautomerization: protonate carbon as oxygen forms the C=O bond",
                  ((c, alpha), (alpha, h), .35), ((acid, h), acid, -.35),
                  (oxygen, (oxygen, c), .35))
        if not first_only:
            self.proton("Water deprotonates the carbonyl oxygen and regenerates hydronium", oxygen, acid)

    def matches(self, target, extras):
        return sorted(Chem.MolToSmiles(Chem.RemoveHs(self.state)).split(".")) == sorted(
            [target, *extras])


def _acetal_path(m, row, key):
    """Two alcohol additions with acid regeneration."""
    c = row.sites[1][1]
    o = next(j for i, j in m.GetSubstructMatches(Chem.MolFromSmarts("C=O")) if i == c)
    first = m.GetNumAtoms()
    alcohol = "OC" if key == "MeOH/H+" else "OCC"
    size = Chem.MolFromSmiles(alcohol).GetNumAtoms()
    second, acid = first + size, first + 2 * size
    reagents = Chem.MolFromSmiles(f"{alcohol}.{alcohol}.[OH3+]")
    path = _Replay(Chem.CombineMols(m, reagents), [first, acid, second])
    path.proton("Protonate the carbonyl oxygen to activate the carbonyl carbon", acid, o)
    path.step("Alcohol attacks and the pi pair moves to oxygen",
              (first, (first, c), .35), ((c, o), o, -.35))
    path.proton("Deprotonate to form the hemiacetal intermediate", first, acid)
    path.proton("Protonate the departing OH so it can leave as water", acid, o)
    path.step("Water leaves as the alkoxy oxygen stabilizes the oxocarbenium ion",
              (first, (first, c), .35), ((c, o), o, -.35))
    path.step("A second alcohol attacks the oxocarbenium carbon",
              (second, (second, c), .35), ((first, c), first, -.35))
    path.proton("Release the acetal and regenerate acid", second, acid)
    if not path.matches(row.products[0], ["O", "[OH3+]"]):
        raise ValueError("Alcohol addition did not reproduce the product, water and acid.")
    return path.steps


def _luche_path(m, row):
    """Formal 1,2 transfer and separate workup, without assigning a Ce complex."""
    if (row.template != "Luche reduction" or len(row.products) != 1
            or len(Chem.GetMolFrags(m)) != 1 or set(row.sites) != {1,2,3,4,5}):
        raise ValueError("Expected a mapped enone and one allylic alcohol.")
    site = tuple(row.sites[i] for i in range(1,6))
    pattern = Chem.MolFromSmarts("[C]=[C]-[CX3](=[O;D1;+0])-[#6]")
    if not any(site == tuple((0,i) for i in match)
               for match in m.GetSubstructMatches(pattern, uniquify=False)):
        raise ValueError("Luche transfer requires a mapped conjugated ketone.")
    carbon, oxygen = site[2][1], site[3][1]
    boron = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[BH4-].O")), [boron,boron+1])
    h = path.hydrogen(boron)
    path.step("1,2 addition: transfer hydride to the carbonyl carbon and move the π pair to oxygen",
              ((boron,h),(h,carbon),.35), ((carbon,oxygen),oxygen,-.35))
    path.proton("Protonate the alkoxide at workup; retain the alkene", boron+1, oxygen)
    if not path.matches(row.products[0], ("B","[OH-]")):
        raise ValueError("Luche transfer disagrees with the alcohol or formal workup fragments.")
    return path.steps


def _polycarbonyl_path(m, row):
    """Illustrate one ordering; preserve the same atom indices through every transfer."""
    changes = row.changes["bond_order_changes"]
    required = set(m.GetSubstructMatches(Chem.MolFromSmarts("[CX3;!$(C-[!#6])]=O")))
    if (not 2 <= len(required) <= 4 or len(changes) != len(required)
            or set(changes) != {(c, o, 2, 1) for c, o in required}):
        raise ValueError("Expected each aldehyde or ketone once, without ester reduction.")
    offset = m.GetNumAtoms()
    donors = Chem.MolFromSmiles(".".join(["[BH4-].O"] * len(changes)))
    state = Chem.CombineMols(m, donors)
    path = _Replay(state, list(range(offset, state.GetNumAtoms())))
    for n, (carbon, oxygen, _, _) in enumerate(changes):
        boron = offset + 2*n
        hydrogen = path.hydrogen(boron)
        path.step(f"Hydride attacks C[{carbon}]; the pi pair moves to O[{oxygen}]",
                  ((boron, hydrogen), (hydrogen, carbon), 0.35),
                  ((carbon, oxygen), oxygen, -0.35))
        # The incoming H is the last neighbor, as in the implicit-H product graph.
        tag = row.changes["center_tags"].get(carbon)
        if tag:
            path.state.GetAtomWithIdx(carbon).SetChiralTag(Chem.ChiralType.values[tag])
    # Complete any newly defined relative ring pair after all additions.
    # The remote tag is a reference for cis/trans, not a further transfer.
    for i, tag in row.changes["center_tags"].items():
        if i not in {c for c, _ in required} and tag:
            path.state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[tag])
    for n, (_, oxygen, _, _) in enumerate(changes):
        path.proton(f"Protonate O[{oxygen}] at workup", offset + 2*n + 1, oxygen)
    if not path.matches(row.products[0], ["B", "[OH-]"] * len(changes)):
        raise ValueError("Hydride replay did not recover the complete product and workup inventory.")
    return path.steps


def _check(row, template, mechanism, sites):
    if row.template != template or row.mechanism != mechanism or row.sites != sites:
        raise ValueError("Carbonyl template or sites do not match the reactants.")


def _amide_reduction(m, row):
    """One formal N–H amide pathway, with oxygen retained in an Al–O–Al ledger."""
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[#6]-[CX3](=O)[NX3;H1,H2]"))
    if len(sites) != 1 or len(Chem.GetMolFrags(m)) != 1:
        raise ValueError("Requires one primary or secondary carboxamide.")
    _, c, o, n = sites[0]
    if (any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
            or (a.GetAtomicNum() != 6 and a.GetIdx() not in (o, n)) for a in m.GetAtoms())
            or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))):
        raise ValueError("Additional reactive groups outside the simple amide replay.")
    _check(row, "LiAlH4 amide reduction", "hydride reduction", {1: (0, c), 2: (0, n)})
    a, b, d, water = range(m.GetNumAtoms(), m.GetNumAtoms() + 4)
    inventory = Chem.MolFromSmiles("[AlH4-].[AlH4-].[AlH4-].O")
    p = _Replay(Chem.CombineMols(m, inventory), [n, a, b, d, water])
    h, proton = p.hydrogen(a), p.hydrogen(n)
    p.step("Hydride removes an amide N–H proton, releasing H2",
           ((a, h), (h, proton), .35), ((n, proton), n, -.35))
    p.step("Trap the oxygen end of the delocalized amidate at aluminum",
           (n, (n, c), .35), ((c, o), (o, a), -.35))
    h = p.hydrogen(b)
    p.step("Transfer hydride to carbon; the C=N pair moves to nitrogen",
           ((b, h), (h, c), .35), ((c, n), n, -.35))
    p.step("Nitrogen reforms C=N as aluminum captures the departing oxygen",
           (n, (n, c), .35), ((c, o), (o, b), -.35))
    h = p.hydrogen(d)
    p.step("Reduce the transient imine with another hydride",
           ((d, h), (h, c), .35), ((n, c), n, -.35))
    p.proton("Protonate nitrogen during separate aqueous workup", water, n)
    target, = row.products
    bridge = Chem.CanonSmiles("[AlH3-]O[AlH3-]")
    if not p.matches(target, [bridge, "[AlH3]", "[H][H]", "[OH-]"]):
        raise ValueError("Amine or aluminum and workup fragments differ from the replay.")
    return p.steps


def _acyl_reduction(m, row):
    """Use two formal aluminate donors; keep the leaving group through workup."""
    chloride = row.template == "LiAlH4 acid chloride reduction"
    leaving_group = "Cl" if chloride else "[OX2]-[#6]"
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[#6]-[CX3](=O)" + leaving_group))
    if (len(sites) != 1 or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or (a.GetAtomicNum() != 6 and a.GetIdx() not in sites[0][2:4])
                   for a in m.GetAtoms())):
        raise ValueError("Requires a single simple ester, lactone or acid chloride.")
    alpha, c, o, leaving, *tail = sites[0]
    ring = m.GetBondBetweenAtoms(c, leaving).IsInRing()
    mapped = [alpha, c, o] if chloride else [c, o, leaving, *([alpha] if ring else []), *tail]
    kind = "acid chloride" if chloride else "lactone" if ring else "ester"
    _check(row, f"LiAlH4 {kind} reduction",
           "hydride reduction", {i: (0, atom) for i, atom in enumerate(mapped, 1)})
    n = m.GetNumAtoms()
    oxygens = [o] if chloride else [o, leaving]
    donors = Chem.MolFromSmiles("[AlH4-].[AlH4-]" + ".O" * len(oxygens))
    p = _Replay(Chem.CombineMols(m, donors), list(range(n, n + donors.GetNumAtoms())))
    for i in range(2):
        h = p.hydrogen(n + i)
        p.step(f"Hydride adds to the {kind} carbonyl" if not i else
               "A second hydride reduces the transient aldehyde",
               ((n + i, h), (h, c), .35), ((c, o), o, -.35))
        if not i:
            p.step("Reform the carbonyl and expel chloride" if chloride else
                   "Reform the carbonyl and break the acyl–oxygen bond",
                   (o, (o, c), .35), ((c, leaving), leaving, -.35))
    for i, oxygen in enumerate(oxygens):
        p.proton("Protonate the alkoxide during aqueous workup", n + 2 + i, oxygen)
    extras = ["[AlH3]", "[AlH3]", "[OH-]", "[Cl-]" if chloride else "[OH-]"]
    if not p.matches(row.products[0], [*row.products[1:], *extras]):
        raise ValueError("Acyl reduction did not recover all alcohols and workup fragments.")
    return p.steps


def _organolithium(m, row, partner, c, o):
    match = partner.GetSubstructMatch(_ORGANOLITHIUM) if partner else ()
    if (not match or any(a.GetAtomicNum() != 6 and a.GetIdx() != match[1] for a in partner.GetAtoms())
            or partner.GetAtomWithIdx(match[0]).GetChiralTag()
            or partner.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))):
        raise ValueError("Requires one hydrocarbon RLi without terminal alkyne H or chiral donor carbon.")
    donor, li = match
    _check(row, "organolithium addition", "carbonyl addition", {1: (0, c), 2: (0, o), 3: (1, donor)})
    n = m.GetNumAtoms()
    state = Chem.CombineMols(m, partner)
    acid = state.GetNumAtoms()
    p = _Replay(Chem.CombineMols(state, Chem.MolFromSmiles("[OH3+]")), [acid])
    p.step("The polarized C–Li bond supplies carbon; the carbonyl pi pair moves to oxygen",
           ((n + donor, n + li), (n + donor, c), .35), ((c, o), o, -.35))
    _addition_face(p, row, c)
    p.proton("Protonate the alkoxide only during separate aqueous workup", acid, o)
    return p, ["[Li+]", "O"]


def _addition_face(path, row, carbon):
    if "donor_face" in row.changes:
        face = row.changes["donor_face"]
        if face not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            raise ValueError("Invalid local addition geometry.")
        path.state.GetAtomWithIdx(carbon).SetChiralTag(Chem.ChiralType.values[face])


def _grignard(m, row, partner, c, o):
    if partner is None or any(a.GetAtomicNum() not in (6, 12, 17, 35, 53)
                              for a in partner.GetAtoms()):
        raise ValueError("Supply a hydrocarbon Grignard partner.")
    match = partner.GetSubstructMatch(_GRIGNARD)
    if not match:
        raise ValueError("Requires a carbon–magnesium bond and a halide.")
    donor, mg, halide = match
    if (sum(a.GetAtomicNum() != 6 for a in partner.GetAtoms()) != 2
            or partner.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))
            or partner.GetAtomWithIdx(donor).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED):
        raise ValueError("Requires a single RMgX without acidic hydrogen or chiral donor carbon.")
    oxygens = [o]
    extras = []
    leaving = None
    if row.template in {"ester Grignard acyl substitution", "acid chloride Grignard acyl substitution"}:
        chloride = row.template.startswith("acid chloride")
        group = "Cl" if chloride else "[OX2]-[CX4]"
        match = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[CX3](=O)!@" + group))
        if not match or match[1:3] != (c, o):
            raise ValueError("Expected an acyclic acyl leaving group.")
        alpha, _, _, leaving = match[:4]
        _check(row, row.template, "acyl substitution then Grignard addition",
               {1: (0, alpha), 2: (0, c), 3: (0, o), 4: (1, donor)})
        if chloride:
            extras.append("[Cl-]")
        else:
            oxygens.append(leaving)
            fragments = Chem.FragmentOnBonds(m, [m.GetBondBetweenAtoms(c, leaving).GetIdx()], addDummies=False)
            indices = []
            parts = Chem.GetMolFrags(fragments, asMols=True, fragsMolAtomMapping=indices)
            extras.append(next(Chem.MolToSmiles(part) for part, ids in zip(parts, indices) if leaving in ids))
    elif row.template == "lactone Grignard acyl substitution":
        ring = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[C](=O)@[OX2]-[CX4]"))
        if not ring:
            raise ValueError("Expected a cyclic ester for lactone addition.")
        alpha, acyl, ox, leaving, tether = ring
        _check(row, "lactone Grignard acyl substitution", "acyl substitution then Grignard addition",
               {1: (0, alpha), 2: (0, acyl), 3: (0, ox), 4: (1, donor),
                5: (0, leaving), 6: (0, tether)})
        oxygens.append(leaving)
    else:
        _check(row, "Grignard addition", "carbonyl addition",
               {1: (0, c), 2: (0, o), 3: (1, donor)})

    # Each C–Mg bond supplies one pair; MgX+ remains a formal counterion.
    state = m
    offsets = []
    for _ in range(2 if leaving is not None else 1):
        offsets.append(state.GetNumAtoms())
        state = Chem.CombineMols(state, partner)
    acid = state.GetNumAtoms()
    state = Chem.CombineMols(state, Chem.MolFromSmiles(".".join(["[OH3+]"] * len(oxygens))))
    path = _Replay(state, list(range(acid, acid + len(oxygens))))
    for i, start in enumerate(offsets):
        if i:
            path.step("Oxygen reforms C=O; the leaving group departs and a transient ketone forms",
                      (o, (o, c), 0.35), ((c, leaving), leaving, -0.35))
        path.step("Second C–Mg pair attacks the new ketone; the pi pair moves to oxygen" if i else
                  "C–Mg attacks carbonyl carbon; pi electrons move to O (acid held for later workup)",
                  ((start + donor, start + mg), (start + donor, c), 0.35), ((c, o), o, -0.35))
    if leaving is None:
        _addition_face(path, row, c)
    for i, oxygen in enumerate(oxygens):
        path.proton("Aqueous workup protonates the alkoxide to give an alcohol", acid + i, oxygen)
    x = partner.GetAtomWithIdx(halide).GetSymbol()
    return path, extras + [Chem.CanonSmiles(f"[Mg+][{x}]")] * len(offsets) + ["O"] * len(oxygens)


def _enamine(m, row, partner, c, o, target):
    rings = m.GetRingInfo().AtomRings()
    if (partner is None or m.GetStereoGroups()
            or (rings and (len(rings) != 1 or c not in rings[0] or not 5 <= len(rings[0]) <= 7))
            or any(a.GetAtomMapNum() for mol in (m, partner) for a in mol.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1
            or not (_chain(partner, 7) or Chem.MolToSmiles(partner) in {"C1CCNC1", "C1CCNCC1", "C1COCCN1"})):
        raise ValueError("Requires an isolated saturated aldehyde or ketone and a supported secondary amine.")
    if row.changes.get("net_inputs") != "[OH3+]" or row.changes.get("coproducts") != ("O", "[OH3+]"):
        raise ValueError("Enamine formation must release water and regenerate the acid shuttle.")
    # _carbonyl_site already requires a single C=O and no other heteroatoms.
    # Select the proton donor from this path, not the first enolizable neighbor.
    sites = {(0, a.GetIdx()) for a in m.GetAtomWithIdx(c).GetNeighbors()
             if a.GetAtomicNum() == 6 and a.GetTotalNumHs() > 0}
    amine = partner.GetSubstructMatch(Chem.MolFromSmarts("C-[NH]-C"))
    if not sites or not amine:
        raise ValueError("Requires an alpha H and a secondary amine.")
    if row.sites.get(1) not in sites:
        raise ValueError("Enamine sites must identify an alpha carbon bearing hydrogen.")
    _, alpha = row.sites[1]
    left, n, right = amine
    _check(row, "enamine formation", "enamine formation",
           {1: (0, alpha), 2: (0, c), 4: (1, n), 5: (1, left), 6: (1, right)})
    product = Chem.MolFromSmiles(target)
    alkenes = [b for b in product.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
    if len(alkenes) != 1:
        raise ValueError("Expected a single enamine double bond.")
    alkene = alkenes[0]
    geometry = alkene.GetStereo()
    if (geometry == Chem.BondStereo.STEREONONE and any(
            s.type == Chem.StereoType.Bond_Double for s in Chem.FindPotentialStereo(product))):
        raise ValueError("Select an explicit E or Z enamine.")
    n += m.GetNumAtoms()
    state = Chem.CombineMols(m, partner)
    acid = state.GetNumAtoms()
    path = _Replay(Chem.CombineMols(state, Chem.MolFromSmiles("[OH3+]")), [alpha, n, acid])
    path.step("Secondary amine attacks carbonyl carbon; the pi pair moves to oxygen",
              (n, (n, c), 0.35), ((c, o), o, -0.35))
    path.proton("Hydronium protonates the alkoxide", acid, o)
    path.proton("Water removes the nitrogen proton to give a carbinolamine", n, acid)
    path.proton("Protonate OH to make water a leaving group", acid, o)
    path.step("Nitrogen forms C=N as water leaves, giving an iminium ion",
              (n, (n, c), 0.35), ((c, o), o, -0.35))
    h = path.hydrogen(alpha)
    label = {Chem.BondStereo.STEREOE: " (E)", Chem.BondStereo.STEREOZ: " (Z)"}.get(geometry, "")
    path.step(f"No N–H remains: water removes alpha H from C[{alpha}]; C=C forms and C=N returns a pair to N{label}",
              (acid, (acid, h), 0.35), ((alpha, h), (alpha, c), -0.35), ((c, n), n, 0.35))
    if geometry != Chem.BondStereo.STEREONONE:
        # Either beta substituent may be first in the input. Match the local
        # arrangement against the exact target rather than assuming CIP order.
        from .planning import _bond_geometries
        beta = next((a.GetIdx() for a in m.GetAtomWithIdx(alpha).GetNeighbors() if a.GetIdx() != c), None)
        bond = path.state.GetBondBetweenAtoms(alpha, c)
        if beta is not None and not bond.IsInRing():
            refs = (beta, n) if bond.GetBeginAtomIdx() == alpha else (n, beta)
            for variant in _bond_geometries(path.state, bond, refs):
                path.state = variant
                if path.matches(target, ["O", "[OH3+]"]):
                    path.steps[-1] = (*path.steps[-1][:3], variant)
                    break
    return path, ["O", "[OH3+]"]


def _cyclize(m, key, row, c, o, target):
    hemi = key == "TsOH (cat)"
    if hemi:
        match = next((site for site in m.GetSubstructMatches(Chem.MolFromSmarts("[OH]-[CX4]"))
                      if (0, site[0]) == row.sites.get(3)), None)
        if not match:
            raise ValueError("Requires a free tethered alcohol.")
        alcohol = match[0]
        tether = Chem.GetShortestPath(m, c, alcohol)
        size = len(tether)
        if (size not in (5, 6) or m.GetRingInfo().NumRings()
                or m.GetAtomWithIdx(c).GetTotalNumHs() != 1
                or any(m.GetAtomWithIdx(i).GetHybridization() != Chem.HybridizationType.SP3
                       for i in tether[1:-1])):
            raise ValueError("Requires a hydroxy aldehyde forming a five- or six-membered ring.")
        first = tether[-1]
        _check(row, f"{size}-membered cyclic hemiacetal formation", "cyclic hemiacetal formation",
               {1: (0, c), 2: (0, o), 3: (0, first),
                **{i: (0, atom) for i, atom in enumerate(tether[1:-1], 4)}})
        state = m
        expose = [first]
    else:
        neighbors = [a.GetIdx() for a in m.GetAtomWithIdx(c).GetNeighbors() if a.GetAtomicNum() == 6]
        if len(neighbors) == 2:
            _check(row, "cyclic ketal protection", "cyclic acetal protection",
                   {1: (0, neighbors[0]), 2: (0, c), 4: (0, neighbors[1])})
        else:
            _check(row, "cyclic acetal protection", "cyclic acetal protection", {1: (0, c)})
        first = m.GetNumAtoms()
        second = first + 3
        state = Chem.CombineMols(m, Chem.MolFromSmiles("OCCO"))
        expose = [first, second]
    acid = state.GetNumAtoms()
    path = _Replay(Chem.CombineMols(state, Chem.MolFromSmiles("[OH3+]")), expose + [acid])
    path.proton("Protonating carbonyl oxygen increases electrophilicity at carbon", acid, o)
    path.step("Tethered OH attacks the planar aldehyde to close the ring" if hemi else
              "One glycol oxygen attacks carbonyl carbon; the pi pair moves to oxygen",
              (first, (first, c), 0.35), ((c, o), o, -0.35))
    if hemi:
        # Only the new center may vary. Keep the same face through deprotonation.
        center = path.state.GetAtomWithIdx(c)
        center.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        path.proton("Water deprotonates ring oxygen, regenerating acid", first, acid)
        if not path.matches(target, ["[OH3+]"]):
            center.InvertChirality()
            path.state.GetAtomWithIdx(c).InvertChirality()
        return path, ["[OH3+]"]
    path.proton("Water deprotonates the incoming oxygen", first, acid)
    path.proton("Convert the original carbonyl oxygen into a water leaving group", acid, o)
    path.step("Water leaves; the adjacent oxygen donates a lone pair to stabilize the oxocarbenium ion",
              (first, (first, c), 0.35), ((c, o), o, -0.35))
    path.step("The other glycol OH attacks, closing a five-membered ring",
              (second, (second, c), 0.35), ((first, c), first, -0.35))
    path.proton("Water removes the last glycol proton and regenerates acid", second, acid)
    return path, ["O", "[OH3+]"]


def _hydrolyze(m, row):
    if row.template == "tethered acetal hydrolysis":
        from ._additional_paths import _opened_geometry

        c, first, second = (row.sites[i][1] for i in (1, 2, 3))
        _check(row, row.template, "acetal hydrolysis", {1: (0, c), 2: (0, first), 3: (0, second)})
        if ((first, c, second) not in m.GetSubstructMatches(
                Chem.MolFromSmarts("[OX2;H0]@[CX4]@[OX2;H0]"), uniquify=False)
                or row.changes.get("net_inputs") != "O.[OH3+]"
                or row.changes.get("coproducts") != ("[OH3+]",) or len(row.products) != 1):
            raise ValueError("Require two tethered oxygens, water and regenerated hydronium.")
        path = _acetal_cleavage(m, c, first, second)
        for _, _, _, state in path.steps:
            _opened_geometry(m, state)
        return path, ["[OH3+]"]
    if row.template in {"dimethyl acetal hydrolysis", "diethyl acetal hydrolysis"}:
        c = row.sites[1][1]
        neighbor = row.sites[2][1]
        _check(row, row.template, row.template, {1: (0, c), 2: (0, neighbor)})
        chain, alcohol = ("[CH3]", "CO") if row.template.startswith("dimethyl") else ("[CH2][CH3]", "CCO")
        arms = [o for i, o, *_ in m.GetSubstructMatches(Chem.MolFromSmarts("[CX4]O" + chain))
                if i == c]
        released = row.products[1:]
        extras = row.changes.get("coproducts")
        if (len(arms) != 2 or not m.GetBondBetweenAtoms(c, neighbor) or m.GetAtomWithIdx(neighbor).GetAtomicNum() != 6
                or released not in {(), (alcohol, alcohol)}
                or row.changes.get("net_inputs") != "O.[OH3+]"
                or extras != ((alcohol, alcohol, "[OH3+]") if not released else ("[OH3+]",))):
            raise ValueError("Require a matching acetal, water, regenerated acid and two alcohols.")
        return _acetal_cleavage(m, c, *arms), extras
    ketal = row.template == "cyclic ketal deprotection"
    center = row.sites[2 if ketal else 1]
    # The prediction template also matches substituted diols. Only ethylene
    # glycol has the CH2–CH2 bridge and coproduct used in this ledger.
    ring = Chem.MolFromSmarts("[CX4]1[OX2][CH2][CH2][OX2]1")
    match = next((r for r in m.GetSubstructMatches(ring) if (0, r[0]) == center), None)
    if not match:
        raise ValueError("Requires a mapped ethylene glycol acetal.")
    c, first, _, _, second = match
    neighbors = [a.GetIdx() for a in m.GetAtomWithIdx(c).GetNeighbors() if a.GetAtomicNum() == 6]
    if len(neighbors) == 2:
        _check(row, "cyclic ketal deprotection", "cyclic ketal deprotection",
               {1: (0, neighbors[0]), 2: (0, c), 3: (0, neighbors[1])})
    elif len(neighbors) == 1 and m.GetAtomWithIdx(c).GetTotalNumHs() == 1:
        _check(row, "cyclic acetal deprotection", "cyclic acetal deprotection", {1: (0, c)})
    else:
        raise ValueError("Requires an aldehyde- or ketone-derived acetal.")

    if row.products[1:]:
        if (row.products[1:] != ("OCCO",) or row.changes.get("net_inputs") != "O.[OH3+]"
                or row.changes.get("coproducts") != ("[OH3+]",)):
            raise ValueError("Require one released ethylene glycol, water and regenerated acid.")
        return _acetal_cleavage(m, c, first, second), ["[OH3+]"]
    return _acetal_cleavage(m, c, first, second), ["OCCO", "[OH3+]"]


def _acetal_cleavage(m, c, first, second):
    water = m.GetNumAtoms()
    acid = water + 1
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("O.[OH3+]")), [water, acid])
    _open_acetal(path, c, first, second, water, acid)
    return path


def _open_acetal(path, c, first, second, water, acid):
    mask = "acetal" if path.state.GetAtomWithIdx(c).GetTotalNumHs() else "ketal"
    group = "an acetal" if mask == "acetal" else "a ketal"
    path.proton(f"Hydronium protonates {group} oxygen to make it a leaving group", acid, second)
    path.step("One C–O bond breaks as the other oxygen stabilizes the oxocarbenium ion",
              (first, (first, c), 0.35), ((c, second), second, -0.35))
    path.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    path.step("Water attacks carbon; the pi pair returns to the alkoxy oxygen",
              (water, (water, c), 0.35), ((first, c), first, -0.35))
    path.proton(f"Water removes a proton to give the hemi{mask}", water, acid)
    path.proton("Protonate the remaining alkoxy oxygen", acid, first)
    path.step("The water-derived oxygen forms C=O as the alcohol leaves",
              (water, (water, c), 0.35), ((c, first), first, -0.35))
    path.proton("Deprotonate the carbonyl oxygen and regenerate hydronium", water, acid)


def _carbonyl_site(m, key, row):
    carbonyls = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))
    glycol = key == "ethylene glycol/H+"
    if glycol:
        site = row.sites[2 if row.template == "cyclic ketal protection" else 1]
        carbonyls = [(c, o) for c, o in carbonyls if (0, c) == site]
    if len(carbonyls) != 1:
        raise ValueError("Requires exactly one matching carbonyl.")
    if key in {"Grignard", "RLi"} and row.mechanism == "carbonyl addition":
        from ._reactivity import _remote_fluoride
        # Isolated ethers and tertiary amines may coordinate the metal but
        # supply no acidic proton. Do not treat an ether as an acyl leaving group.
        c, o = carbonyls[0]
        if any(a.GetAtomicNum() != 6 and a.GetIdx() != o for a in m.GetAtomWithIdx(c).GetNeighbors()):
            raise ValueError("Direct carbon addition requires an aldehyde or ketone.")
        for atom in m.GetAtoms():
            if atom.GetAtomicNum() == 6 or atom.GetIdx() == o:
                continue
            if key == "Grignard" and _remote_fluoride(m, c, atom):
                continue
            if (atom.GetDegree() != {8: 2, 7: 3}.get(atom.GetAtomicNum()) or atom.IsInRing()
                    or any(a.GetAtomicNum() != 6 or not (a.GetIsAromatic() or
                           a.GetHybridization() == Chem.HybridizationType.SP3) for a in atom.GetNeighbors())):
                raise ValueError("Unsupported spectator for this carbonyl addition replay.")
        if m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C")):
            raise ValueError("Terminal alkyne H competes with carbon addition.")
        return c, o
    acid_chloride = key == "Grignard" and row.template == "acid chloride Grignard acyl substitution"
    allowed = {6, 8, 35} if glycol else {6, 8, 17} if acid_chloride else {6, 8}
    if glycol and all(a.GetAtomicNum() != 7 or (a.GetDegree() == 1 and
                      a.GetBonds()[0].GetBondType() == Chem.BondType.TRIPLE and
                      a.GetNeighbors()[0].GetAtomicNum() == 6) for a in m.GetAtoms()):
        allowed.add(7)  # Nitrile spectator during anhydrous protection, not aqueous hydrolysis.
    count = sum(a.GetAtomicNum() == 8 for a in m.GetAtoms())
    if (any(a.GetAtomicNum() not in allowed for a in m.GetAtoms())
            or (acid_chloride and (count != 1 or sum(a.GetAtomicNum() == 17 for a in m.GetAtoms()) != 1))
            or (not glycol and count != 1 and not (count == 2 and key in {"Grignard", "TsOH (cat)"})
                and not (key == "TsOH (cat)" and count == 3
                         and len(m.GetSubstructMatches(Chem.MolFromSmarts("[OH]-[CX4]"))) == 2))
            or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))):
        raise ValueError("Unsupported functional groups for this carbonyl replay.")
    return carbonyls[0]


def _carbonyl_path(m, key, row, partner):
    """Replay one candidate and require exact products, including spectator fragments."""
    for mol in (m, partner):
        if mol is not None and (len(Chem.GetMolFrags(mol)) != 1 or any(
                a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                for a in mol.GetAtoms())):
            raise ValueError("Requires neutral, connected, unlabeled closed-shell reactants.")
    target, *released = row.products
    if released and key != "H2O/H+":
        raise ValueError("Unexpected additional carbonyl products.")
    if not target or Chem.MolFromSmiles(target) is None:
        raise ValueError("Invalid carbonyl target.")
    if key == "H2O/H+" and partner is None:
        path, extras = _hydrolyze(m, row)
    else:
        c, o = _carbonyl_site(m, key, row)
        if key == "Grignard":
            path, extras = _grignard(m, row, partner, c, o)
        elif key == "RLi":
            path, extras = _organolithium(m, row, partner, c, o)
        elif key == "secondary amine/H+":
            path, extras = _enamine(m, row, partner, c, o, target)
        elif key in {"ethylene glycol/H+", "TsOH (cat)"} and partner is None:
            path, extras = _cyclize(m, key, row, c, o, target)
        else:
            raise ValueError("Unsupported carbonyl reagent or partner.")
    if not path.matches(target, [*released, *extras]):
        raise ValueError("Arrow products differ from the selected carbonyl stereoisomer or byproducts.")
    return path.steps
