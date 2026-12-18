"""Conjugate addition to one enone, with a formal enolate ledger."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from .planning import _symmetric_dialkylcuprate


_CU = "Gilman then H3O+"
_AMINE = "aza-Michael"
_ENONE = Chem.MolFromSmarts("[OX1]=[CX3](-[#6])-[CX3]=[CX3]")


def _register(add, partners):
    add(_CU + "|R2CuLi then H3O+", "conjugate addition",
        "Transfer one alkyl group to the beta carbon. Acid workup protonates the enolate.",
        "One enone and a symmetric methyl or primary dialkylcuprate. Formal transfer, not a copper cycle.",
        "CC(=O)C=C", "Gilman conjugate addition")
    add(_AMINE + "|amine conjugate addition", "conjugate addition",
        "Nitrogen adds at the beta carbon. Proton transfer restores the ketone.",
        "One enone and a primary or secondary alkylamine. No imine equilibrium or repeated addition.",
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


def _donor(partner, copper):
    if copper:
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


def _flow(m, partner, copper, site, donor):
    o, c, alpha, beta = site
    n = m.GetNumAtoms()
    incoming = n + donor[0]
    mixture = Chem.CombineMols(m, partner)
    if copper:
        base = mixture.GetNumAtoms()
        mixture = Chem.CombineMols(mixture, Chem.MolFromSmiles("[OH3+]"))
        path = _Replay(mixture, [base])
        source = (incoming, n + donor[1])
        title = "Formal alkyl transfer to beta carbon gives an enolate and neutral RCu"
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
    path.step("Protonate the alpha carbon and restore the ketone",
              (o, (o, c), .35), ((c, alpha), (alpha, h), -.35), ((base, h), base, .35))
    return path


def _predict(m, partner, key, medium, notes):
    copper = key == _CU
    site, donor = _acceptor(m), _donor(partner, copper)
    if not site or not donor:
        notes.append("Check for a single conjugated ketone and a compatible donor.")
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
        notes.append("Li+ omitted. Hydronium enters only at workup. The C–Cu transfer summarizes "
                     "organocopper chemistry; coordination and individual copper steps are not established.")
    else:
        reason += "The ketone survives. Direct attack at the carbonyl could lead to reversible condensation."
        notes.append("A second amine illustrates a proton relay and is regenerated. No external acid is required.")
    path = _flow(m, partner, copper, site, donor)
    fragments = Chem.GetMolFrags(path.state, asMols=True)
    product, *extras = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in fragments]
    changes = dict(enone_site=site, net_inputs="[OH3+]" if copper else Chem.MolToSmiles(partner),
                   coproducts=tuple(extras))
    row = _row(product, "conjugate addition", "Gilman conjugate addition" if copper else "aza-Michael addition",
               reason, "No face assigned for beta attack or alpha protonation.", changes)
    row["sites"] = {1: (0, beta), 2: (0, alpha), 3: (0, c), 4: (0, o), 5: (1, donor[0])}
    return [row]


def _path(m, partner, key, row):
    copper = key == _CU
    path = _flow(m, partner, copper, row.changes["enone_site"], _donor(partner, copper))
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Conjugate addition did not reproduce every fragment.")
    return path.steps
