"""Conjugate addition to an enone or alkyl acrylate, with an enolate ledger."""

from rdkit import Chem

from ._carbonyl_flow import _Replay, _open_acetal
from ._exam_workups import _row
from .planning import _symmetric_dialkylcuprate


_CU = "Gilman then H3O+"
_AMINE = "aza-Michael"
_ENONE = Chem.MolFromSmarts("[OX1]=[CX3](-[#6])-[CX3]=[CX3]")
_ACRYLATE = Chem.MolFromSmarts("[OX1]=[CX3](-[OX2]-[CX4])-[CH]=[CH2]")
_DIALKYLAMINE = Chem.MolFromSmarts("[NH;D2;+0]([CX4])[CX4]")


def _register(add, partners):
    add(_CU + "|R2CuLi then H3O+", "conjugate addition",
        "Transfer one organic group to the beta carbon. Acid workup protonates the enolate.",
        "One enone and a symmetric methyl, primary alkyl or aryl cuprate. Formal transfer, not a copper cycle.",
        "CC(=O)C=C", "Gilman conjugate addition")
    add(_AMINE + "|amine conjugate addition", "conjugate addition",
        "Nitrogen adds at the beta carbon. Proton transfer restores the carbonyl.",
        "One enone and a primary or secondary alkylamine, or a simple alkyl acrylate and a "
        "secondary alkylamine. No repeated addition or preference over carbonyl attack.",
        "O=C1C=CCCC1", "aza-Michael addition")
    partners.update({_CU: "C[Cu-]C", _AMINE: "CN"})


def _acceptor(m):
    matches = m.GetSubstructMatches(_ENONE)
    if len(matches) != 1 or len(Chem.GetMolFrags(m)) != 1:
        return None
    o, c, _, alpha, beta = matches[0]
    if any((a.GetIdx() != o and a.GetAtomicNum() != 6) or a.GetFormalCharge()
           or a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        return None
    if m.HasSubstructMatch(Chem.MolFromSmarts("O=C-C=C-C=C")):
        return None
    return o, c, alpha, beta


def _acrylate(m, partner):
    """One unsubstituted acrylate, saturated alkyl arm and dialkylamine."""
    if partner is None or not partner.HasSubstructMatch(_DIALKYLAMINE):
        return None
    match = m.GetSubstructMatch(_ACRYLATE)
    if not match or len(Chem.GetMolFrags(m)) != 1:
        return None
    o, c, alkoxy, _, alpha, beta = match
    if any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or
           (a.GetIdx() not in (o, alkoxy, c, alpha, beta) and
            (a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3))
           for a in m.GetAtoms()):
        return None
    return o, c, alpha, beta


def _donor(partner, copper):
    if copper:
        aryl = partner.GetSubstructMatch(Chem.MolFromSmarts("c-[Cu-;D2]-c"))
        if aryl:
            if any(a.GetAtomMapNum() or a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (3, 6, 8, 29)
                   or (a.GetAtomicNum() == 8 and (a.GetDegree() != 2 or a.GetFormalCharge()))
                   or (a.GetAtomicNum() == 6 and (a.GetFormalCharge() or not (
                       a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3)))
                   for a in partner.GetAtoms()):
                return None
            lithium = [a for a in partner.GetAtoms() if a.GetAtomicNum() == 3]
            if (len(lithium) > 1 or any(a.GetDegree() or a.GetFormalCharge() != 1 for a in lithium)
                    or len(Chem.GetMolFrags(partner)) != 1 + len(lithium)
                    or sum(a.GetAtomicNum() == 29 for a in partner.GetAtoms()) != 1):
                return None
            ranks = Chem.CanonicalRankAtoms(partner, breakTies=False)
            return aryl[:2] if ranks[aryl[0]] == ranks[aryl[2]] else None
        if not _symmetric_dialkylcuprate(partner) or partner.GetRingInfo().NumRings():
            return None
        match = partner.GetSubstructMatch(Chem.MolFromSmarts("[CH2,CH3]-[Cu-]-[CH2,CH3]"))
        if match and Chem.GetFormalCharge(partner) == -1:
            return match[:2]
    elif (len(Chem.GetMolFrags(partner)) == 1
          and all(a.GetAtomicNum() in (6, 7) and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                  for a in partner.GetAtoms())
          and all(b.GetBondType() == Chem.BondType.SINGLE for b in partner.GetBonds())
          and sum(a.GetAtomicNum() == 7 for a in partner.GetAtoms()) == 1):
        return partner.GetSubstructMatch(Chem.MolFromSmarts("[NX3;H1,H2]-[CX4]"))[:1]


def _flow(m, partner, copper, site, donor, hydrolyze=False):
    o, c, alpha, beta = site
    n = m.GetNumAtoms()
    incoming = n + donor[0]
    mixture = Chem.CombineMols(m, partner)
    if copper:
        base = mixture.GetNumAtoms()
        mixture = Chem.CombineMols(mixture, Chem.MolFromSmiles("[OH3+].O.[OH3+]" if hydrolyze else "[OH3+]"))
        path = _Replay(mixture, [base, base+1, base+2] if hydrolyze else [base])
        source = (incoming, n + donor[1])
        title = "Formal carbon transfer to beta carbon gives an enolate and neutral RCu"
    else:
        base = mixture.GetNumAtoms() + donor[0]
        path = _Replay(Chem.CombineMols(mixture, partner), [incoming])
        source = incoming
        title = "Amine attack at beta carbon gives a zwitterion with N+ and enolate O−"
    path.step(title, (source, (incoming, beta), .35), ((beta, alpha), (alpha, c), -.35),
              ((c, o), o, .35))
    if not copper:
        path.proton("A second amine shuttles a proton from the attached nitrogen", incoming, base)
    h = path.hydrogen(base)
    path.step("Protonate the alpha carbon and restore the carbonyl",
              (o, (o, c), .35), ((c, alpha), (alpha, h), -.35), ((base, h), base, .35))
    if hydrolyze:
        acetal = Chem.MolFromSmarts("c-[CH]1O[CH2][CH2]O1")
        main = set(Chem.GetMolFrags(path.state)[0])
        (_, carbon, first, _, _, second), = [match for match in path.state.GetSubstructMatches(acetal)
                                             if match[0] in main]
        _open_acetal(path, carbon, first, second, base+1, base+2)
    return path


def _predict(m, partner, key, medium, notes):
    copper = key == _CU
    ester = None if copper else _acrylate(m, partner)
    site, donor = ester or _acceptor(m), _donor(partner, copper)
    if not site or not donor:
        notes.append("Check the conjugated ketone and donor." if copper else
                     "Use one enone with an alkylamine or a simple alkyl acrylate with a secondary alkylamine.")
        return []
    if copper and medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether"}:
        notes.append("Use dry ether or THF. Acid is reserved for workup.")
        return []
    if not copper and medium not in {"", "thf", "ether", "ethanol", "etoh", "methanol", "meoh", "water", "h2o"}:
        notes.append("Requires a free amine; strongly acidic conditions suppress nitrogen attack.")
        return []
    o, c, alpha, beta = site
    reason = (f"Conjugation with C[{c}]=O makes beta C[{beta}] electrophilic. "
              f"Attack there can delocalize charge onto O[{o}]. Protonation at C[{alpha}] restores C=O. ")
    if copper:
        reason += "A soft organocuprate can transfer one group by 1,4 addition rather than direct carbonyl attack."
        notes.append("Li+ retained if supplied. Hydronium enters only at workup. The C–Cu transfer summarizes "
                     "organocopper chemistry; coordination and individual copper steps are not established.")
    else:
        reason += ("The ester survives this path. Check competing ester aminolysis and polymerization."
                   if ester else "The ketone survives. Direct attack at the carbonyl could lead to reversible condensation.")
        notes.append("A second amine illustrates a proton relay and is regenerated. No external acid is required.")
    path = _flow(m, partner, copper, site, donor)
    fragments = Chem.GetMolFrags(path.state, asMols=True)
    product, *extras = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in fragments]
    changes = dict(enone_site=site, net_inputs="[OH3+]" if copper else Chem.MolToSmiles(partner),
                   coproducts=tuple(extras))
    row = _row(product, "conjugate addition", "Gilman conjugate addition" if copper else "aza-Michael addition",
               reason, "No face assigned for beta attack or alpha protonation.", changes)
    row["sites"] = {1: (0, beta), 2: (0, alpha), 3: (0, c), 4: (0, o), 5: (1, donor[0])}
    if copper and len(Chem.MolFromSmiles(product).GetSubstructMatches(
            Chem.MolFromSmarts("c-[CH]1O[CH2][CH2]O1"))) == 1:
        notes.append("A brief quench may retain the acetal. Sustained aqueous acid also unmasks "
                     "the aldehyde; glycol and the formal copper residue are in the balance.")
        path = _flow(m, partner, copper, site, donor, True)
        product, *extras = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in Chem.GetMolFrags(path.state, asMols=True)]
        opened = {**row, "products": (product,), "selectivity": reason + " Continue acid hydrolysis.",
                  "changes": {**changes, "net_inputs": "[OH3+].O.[OH3+]", "coproducts": tuple(extras),
                              "acetal_workup": True}}
        return [row, opened]
    return [row]


def _path(m, partner, key, row):
    copper = key == _CU
    path = _flow(m, partner, copper, row.changes["enone_site"], _donor(partner, copper),
                 row.changes.get("acetal_workup", False))
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Conjugate addition did not reproduce every fragment.")
    return path.steps
