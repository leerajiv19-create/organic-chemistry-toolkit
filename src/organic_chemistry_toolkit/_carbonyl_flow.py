"""Balanced carbonyl replays. Hydronium represents an acid proton shuttle;
in Grignard ledgers it is reserved for the separate aqueous workup.
"""

from rdkit import Chem

from ._imine_flow import _chain


class _Replay:
    def __init__(self, state, expose):
        self.state = Chem.AddHs(state, onlyOnAtoms=expose)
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

    def matches(self, target, extras):
        return sorted(Chem.MolToSmiles(Chem.RemoveHs(self.state)).split(".")) == sorted(
            [target, *extras])


def _check(row, template, mechanism, sites):
    if row.template != template or row.mechanism != mechanism or row.sites != sites:
        raise ValueError("Carbonyl template or sites do not match the reactants.")


def _grignard(m, row, partner, c, o):
    if partner is None or any(a.GetAtomicNum() not in (6, 12, 17, 35, 53)
                              for a in partner.GetAtoms()):
        raise ValueError("Supply a hydrocarbon Grignard partner.")
    match = partner.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[Mg;D2]-[Cl,Br,I;D1]"))
    if not match:
        raise ValueError("Requires a carbon–magnesium bond and a halide.")
    donor, mg, halide = match
    if (sum(a.GetAtomicNum() != 6 for a in partner.GetAtoms()) != 2
            or partner.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))
            or partner.GetAtomWithIdx(donor).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED):
        raise ValueError("Requires a single RMgX without acidic hydrogen or chiral donor carbon.")
    oxygens = [o]
    if sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2:
        ring = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[C](=O)@[OX2]-[CX4]"))
        if not ring:
            raise ValueError("Two oxygens are supported only for a lactone with excess RMgX.")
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
    for _ in oxygens:
        offsets.append(state.GetNumAtoms())
        state = Chem.CombineMols(state, partner)
    acid = state.GetNumAtoms()
    state = Chem.CombineMols(state, Chem.MolFromSmiles(".".join(["[OH3+]"] * len(oxygens))))
    path = _Replay(state, list(range(acid, acid + len(oxygens))))
    for i, start in enumerate(offsets):
        if i:
            path.step("Oxygen reforms C=O; acyl C–O cleavage opens the lactone to a keto alkoxide",
                      (o, (o, c), 0.35), ((c, leaving), leaving, -0.35))
        path.step("Second C–Mg pair attacks the new ketone; the pi pair moves to oxygen" if i else
                  "C–Mg attacks carbonyl carbon; pi electrons move to O (acid held for later workup)",
                  ((start + donor, start + mg), (start + donor, c), 0.35), ((c, o), o, -0.35))
    for i, oxygen in enumerate(oxygens):
        path.proton("Aqueous workup protonates the alkoxide to give an alcohol", acid + i, oxygen)
    x = partner.GetAtomWithIdx(halide).GetSymbol()
    return path, [Chem.CanonSmiles(f"[Mg+][{x}]"), "O"] * len(oxygens)


def _enamine(m, row, partner, c, o, target):
    if not _chain(m, 8) or not _chain(partner, 7):
        raise ValueError("Requires a straight-chain alkanal and secondary dialkylamine.")
    aldehyde = m.GetSubstructMatch(Chem.MolFromSmarts("C-[CH2]-[CH]=O"))
    amine = partner.GetSubstructMatch(Chem.MolFromSmarts("C-[NH]-C"))
    if not aldehyde or not amine:
        raise ValueError("Requires an aldehyde with an alpha methylene and a secondary amine.")
    beta, alpha, carbon, _ = aldehyde
    left, n, right = amine
    _check(row, "enamine formation", "enamine formation",
           {1: (0, alpha), 2: (0, carbon), 4: (1, n), 5: (1, left), 6: (1, right)})
    geometry, = (b.GetStereo() for b in Chem.MolFromSmiles(target).GetBonds()
                 if b.GetBondType() == Chem.BondType.DOUBLE)
    if geometry not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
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
    label = "E" if geometry == Chem.BondStereo.STEREOE else "Z"
    path.step(f"No N–H remains: water removes alpha H; C=C forms and C=N returns a pair to N ({label})",
              (acid, (acid, h), 0.35), ((alpha, h), (alpha, c), -0.35), ((c, n), n, 0.35))
    bond = path.state.GetBondBetweenAtoms(alpha, c)
    refs = (beta, n) if bond.GetBeginAtomIdx() == alpha else (n, beta)
    bond.SetStereoAtoms(*refs)
    bond.SetStereo(geometry)
    Chem.SetDoubleBondNeighborDirections(path.state)
    return path, ["O", "[OH3+]"]


def _cyclize(m, key, row, c, o, target):
    hemi = key == "TsOH (cat)"
    if hemi:
        match = m.GetSubstructMatch(Chem.MolFromSmarts("[OH]-[CX4]"))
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


def _carbonyl_path(m, key, row, partner):
    """Replay one candidate and require exact products, including spectator fragments."""
    for mol in (m, partner):
        if mol is not None and (len(Chem.GetMolFrags(mol)) != 1 or any(
                a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                for a in mol.GetAtoms())):
            raise ValueError("Requires neutral, connected, unlabeled closed-shell reactants.")
    target, = row.products
    if not target or Chem.MolFromSmiles(target) is None:
        raise ValueError("Invalid carbonyl target.")
    carbonyls = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))
    if len(carbonyls) != 1:
        raise ValueError("Requires exactly one carbonyl.")
    c, o = carbonyls[0]
    allowed = {6, 8, 35} if key == "ethylene glycol/H+" else {6, 8}
    count = sum(a.GetAtomicNum() == 8 for a in m.GetAtoms())
    if (any(a.GetAtomicNum() not in allowed for a in m.GetAtoms())
            or (count != 1 and not (count == 2 and key in {"Grignard", "TsOH (cat)"}))
            or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))):
        raise ValueError("Unsupported functional groups for this carbonyl replay.")
    if key == "Grignard":
        path, extras = _grignard(m, row, partner, c, o)
    elif key == "secondary amine/H+":
        path, extras = _enamine(m, row, partner, c, o, target)
    elif key in {"ethylene glycol/H+", "TsOH (cat)"} and partner is None:
        path, extras = _cyclize(m, key, row, c, o, target)
    else:
        raise ValueError("Unsupported carbonyl reagent or partner.")
    if not path.matches(target, extras):
        raise ValueError("Arrow products differ from the selected carbonyl stereoisomer or byproducts.")
    return path.steps
