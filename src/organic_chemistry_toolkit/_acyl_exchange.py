"""Single acyl substitutions. Keep the detached fragment in the electron ledger."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row


_SITE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])!@[Cl,$([OX2]-[CH3,CH2,CH;X4]),$([NX3;+0])]")
_AMINE = Chem.MolFromSmarts("[NX3;H1,H2;+0]-[#6]")
_ACETATE = "acetate acylation"
_AMINOLYSIS = "ester aminolysis"
_CHLORIDE = "acid chloride hydrolysis"
_AMIDE = "amide hydrolysis"
_ESTER = "ester hydrolysis"
_ACID = "H2O/H+"
_PAIR = "acyl chloride + nucleophile"
_INPUTS = {_CHLORIDE: "O.O", _ACETATE: "[O-]C(C)=O",
           _ESTER: "O.[OH3+]", _AMIDE: "O.[OH3+]"}


def _simple(m, allowed):
    return (len(Chem.GetMolFrags(m)) == 1
            and all(not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                    and (a.GetIdx() in allowed or a.GetAtomicNum() == 6) for a in m.GetAtoms())
            and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                    or {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= allowed
                    for b in m.GetBonds()))


def _flow(m, name, sites, partner):
    c, o, x = sites
    n = m.GetNumAtoms()
    if name in {"acylation by amine", "acylation by alcohol"}:
        atom = next(a for a in partner.GetAtoms() if a.GetAtomicNum() in (7, 8))
        attack = n + atom.GetIdx()
        base = partner if atom.GetAtomicNum() == 7 else Chem.MolFromSmiles("CCN(CC)CC")
        scavenger = n + partner.GetNumAtoms() + next(a.GetIdx() for a in base.GetAtoms()
                                                     if a.GetAtomicNum() == 7)
        donor = Chem.CombineMols(partner, base)
    elif name == _AMINOLYSIS:
        attack = n + partner.GetSubstructMatch(_AMINE)[0]
        donor = partner
    else:
        attack = n
        donor = Chem.MolFromSmiles(_INPUTS[name])
    acid = name in {_ESTER, _AMIDE}
    expose = [n, n + 1] if acid else [attack]
    p = _Replay(Chem.CombineMols(m, donor), expose)
    if acid:
        p.proton("Protonate the carbonyl oxygen to make carbon more electrophilic", n + 1, o)
    p.step("Add the nucleophile and move the carbonyl π pair to oxygen",
           (attack, (attack, c), .35), ((c, o), o, -.35))
    if acid:
        p.proton("Water removes a proton from the incoming oxygen", attack, n + 1)
        p.proton("Protonate the leaving group so it can depart neutral", n + 1, x)
    p.step("Restore C=O and release the leaving group",
           (o, (o, c), .35), ((c, x), x, -.35))
    if acid:
        p.proton("Return the carbonyl proton to water", o, n + 1)
        if name == _AMIDE:
            p.proton("Acid traps the released amine as an ammonium ion", n + 1, x)
    elif name == _CHLORIDE:
        p.proton("Water removes a proton from the acid oxonium ion", attack, n + 1)
    elif name == _AMINOLYSIS:
        p.proton("The departing alkoxide accepts a proton from nitrogen", attack, x)
    elif name in {"acylation by amine", "acylation by alcohol"}:
        p.proton("The amine base captures the excess proton", attack, scavenger)
    return p


def _predict(m, key, medium, temperature, partner, notes):
    if key not in {_ACID, _PAIR, "NaOAc"}:
        return None
    matches = m.GetSubstructMatches(_SITE)
    if len(matches) != 1 or not _simple(m, set(matches[0])):
        return None
    _, c, o, x = matches[0]
    element = m.GetAtomWithIdx(x).GetSymbol()
    if key == _ACID:
        name = {"O": _ESTER, "N": _AMIDE, "Cl": _CHLORIDE}[element]
        if medium not in {"", "water", "h2o", "aqueous"}:
            notes.append("Hydrolysis requires aqueous acid.")
            return []
    elif key == "NaOAc" and element == "Cl":
        name = _ACETATE
    elif (key == _PAIR and element == "O" and partner.HasSubstructMatch(_AMINE)
          and _simple(partner, {partner.GetSubstructMatch(_AMINE)[0]})):
        name = _AMINOLYSIS
    else:
        return None
    notes.clear()
    if key != _ACID and medium not in {"", "thf", "drythf", "ether", "dcm", "dmf", "toluene", "acetonitrile"}:
        notes.append("Assumes a nonprotic medium. Water or alcohol can compete for the acyl group.")
        return []
    reason = {
        _CHLORIDE: "Chloride is a good leaving group. Water can attack without prior acid activation.",
        _ACETATE: "Acetate attacks through oxygen. Chloride leaves to give an anhydride. Sodium is omitted.",
        _ESTER: "Excess water favors hydrolysis over re-esterification. Protonation lets alcohol leave.",
        _AMIDE: "Nitrogen donation reduces electrophilicity. Protonation permits neutral departure; acid traps the amine.",
        _AMINOLYSIS: "Amine nitrogen adds to the carbonyl. Collapse and proton transfer release an alcohol.",
    }[name]
    notes.append(reason)
    if name == _AMIDE:
        notes.append("Assumes heating in aqueous acid. Hydronium is consumed overall.")
    if name == _AMINOLYSIS and partner.HasSubstructMatch(Chem.MolFromSmarts("c-N")):
        notes.append("Delocalization into the aromatic ring reduces nitrogen nucleophilicity.")
    if name in {_ESTER, _AMIDE, _AMINOLYSIS}:
        notes.append("Conditional endpoint assuming sufficient time and heating as needed. No conversion estimated.")
        if name in {_AMIDE, _AMINOLYSIS} and temperature is not None and temperature <= 25:
            notes.append("The specified temperature does not justify assuming forcing conditions.")
            return []
    sites = c, o, x
    p = _flow(m, name, sites, partner)
    indices = []
    fragments = Chem.GetMolFrags(p.state, asMols=True, fragsMolAtomMapping=indices)
    parts = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in fragments]
    product = parts.pop(next(i for i, atoms in enumerate(indices) if c in atoms))
    extras = tuple(parts)
    notes.append("Also formed or regenerated in the ledger: " + ", ".join(extras))
    changes = dict(acyl_exchange=sites, coproducts=extras)
    if name != _AMINOLYSIS:
        changes["net_inputs"] = _INPUTS[name]
    row = _row(product, "nucleophilic acyl substitution", name, reason,
               "No configuration assigned to the transient tetrahedral center.", changes)
    row["sites"] = {i: (0, atom) for i, atom in enumerate(sites, 1)}
    return [row]


def _path(m, row, partner):
    if "acyl_exchange" in row.changes:
        sites = row.changes["acyl_exchange"]
    else:
        sites = m.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)Cl"))
    p = _flow(m, row.template, sites, partner)
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Acyl substitution ledger does not reproduce all fragments.")
    return p.steps
