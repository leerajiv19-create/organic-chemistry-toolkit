"""Separate an N–H quench from successive attack on a dialkyl carbonate."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row


_AMIDE = Chem.MolFromSmarts("[#6]-[CX3](=O)-[NX3;H1,H2;+0]")
_CARBONATE = Chem.MolFromSmarts("[CH3,CH2]-[OX2]!@[CX3](=O)!@[OX2]-[CH3,CH2]")
_RMgX = Chem.MolFromSmarts("[#6]-[Mg;D2]-[Cl,Br,I;D1]")
_DRY = {"", "ether", "dryether", "diethylether", "thf", "drythf"}


def _hydrocarbon_except(mol, indices):
    return (len(Chem.GetMolFrags(mol)) == 1
            and all((a.GetIdx() in indices or a.GetAtomicNum() == 6) and not a.GetFormalCharge()
                    and not a.GetNumRadicalElectrons() and not a.GetAtomMapNum() for a in mol.GetAtoms())
            and not mol.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C")))


def _scope(m, partner, medium):
    match = partner.GetSubstructMatch(_RMgX)
    if (medium not in _DRY or not match or not _hydrocarbon_except(partner, match[1:])
            or partner.GetAtomWithIdx(match[0]).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED):
        return None
    amide = m.GetSubstructMatch(_AMIDE)
    if amide and _hydrocarbon_except(m, amide[2:]):
        return (amide[-1],), match
    carbonate = m.GetSubstructMatch(_CARBONATE)
    if carbonate and _hydrocarbon_except(m, carbonate[1:5]):
        _, first, c, o, second, _ = carbonate
        # Equivalent alkoxy arms avoid claiming an order of displacement.
        ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
        if ranks[first] == ranks[second]:
            return (c, o, first, second), match
    return None


def _flow(m, partner, site, metal):
    donor, mg, _ = metal
    count = 1 if len(site) == 1 else 3
    mixture = m
    offsets = []
    for _ in range(count):
        offsets.append(mixture.GetNumAtoms())
        mixture = Chem.CombineMols(mixture, partner)
    acid = mixture.GetNumAtoms()
    mixture = Chem.CombineMols(mixture, Chem.MolFromSmiles(".".join(["[OH3+]"] * count)))
    if count == 1:
        nitrogen, = site
        path = _Replay(mixture, [nitrogen, acid])
        h = path.hydrogen(nitrogen)
        r, magnesium = offsets[0] + donor, offsets[0] + mg
        path.step("The carbon–magnesium pair takes an amide proton, releasing hydrocarbon",
                  ((r, magnesium), (r, h), .35), ((nitrogen, h), nitrogen, -.35))
        path.proton("Later aqueous acid restores the amide N–H bond", acid, nitrogen)
        return path
    c, o, *leaving = site
    path = _Replay(mixture, list(range(acid, acid + count)))
    for i, offset in enumerate(offsets):
        r, magnesium = offset + donor, offset + mg
        name = ("carbonate", "ester", "ketone")[i]
        path.step(f"Equivalent {i+1}: attack the {name} carbonyl and move its π electrons to oxygen",
                  ((r, magnesium), (r, c), .35), ((c, o), o, -.35))
        if i < 2:
            path.step("Expel alkoxide to form the " + ("ester" if i == 0 else "ketone"),
                      (o, (o, c), .35), ((c, leaving[i]), leaving[i], -.35))
    for i, base in enumerate([o, *leaving]):
        path.proton("Workup: protonate the tertiary alkoxide" if i == 0 else
                    "Workup: protonate a displaced alkoxide", acid + i, base)
    return path


def _predict(m, partner, scope, notes):
    site, metal = scope
    path = _flow(m, partner, site, metal)
    amide = len(site) == 1
    indices = []
    fragments = Chem.GetMolFrags(path.state, asMols=True, fragsMolAtomMapping=indices)
    targets = [site[0]]
    if amide:
        targets.append(m.GetNumAtoms() + metal[0])
    main, extras = [], []
    for f, atoms in zip(fragments, indices):
        group = main if any(i in atoms for i in targets) else extras
        group.append(Chem.MolToSmiles(Chem.RemoveHs(f)))
    if amide:
        reason = ("Amide N–H proton transfer consumes one equivalent before carbonyl addition. "
                  "The amidate is protonated on workup. Recovered starting amide and hydrocarbon form together.")
        name, kind = "amide N-H Grignard quench", "proton transfer"
        inputs = "[OH3+]"
    else:
        reason = ("Two successive substitutions displace the two alkoxy groups. "
                  "The resulting ketone can accept a third carbon donor. Acid then releases the alcohol.")
        name, kind = "carbonate Grignard addition", "successive acyl substitution and addition"
        inputs = ".".join([Chem.MolToSmiles(partner)] * 2 + ["[OH3+]"] * 3)
    notes[:] = [("Illustrating one equivalent of RMgX." if amide else
                 "Assumes at least three equivalents of the same RMgX. No selective stopping assumed."),
                "Hydronium is reserved for a separate acid workup. MgX+ is formal charge bookkeeping."]
    changes = dict(grignard_scope=site, net_inputs=inputs, coproducts=tuple(extras))
    row = _row(main[0], kind, name, reason, "No new configuration assigned.", changes)
    row.update(products=tuple(main), sites={1: (0, site[0]), 2: (1, metal[0])})
    return [row]


def _path(m, partner, row):
    scope = _scope(m, partner, "")
    if not scope or scope[0] != row.changes["grignard_scope"]:
        raise ValueError("Expected a supported amide N–H or carbonate.")
    path = _flow(m, partner, *scope)
    if not path.matches(row.products[0], [*row.products[1:], *row.changes["coproducts"]]):
        raise ValueError("Grignard replay failed to reproduce every fragment.")
    return path.steps
