"""Separate borohydride site selection from extent and facial selectivity."""

from rdkit import Chem


_MEDIA = {"", "meoh", "methanol", "ch3oh", "etoh", "ethanol", "ch3ch2oh",
          "thf/water", "water/thf", "thf/h2o", "h2o/thf", "aqueousthf"}


def _carbonyl_plan(mol, features, key, medium, temperature):
    if key not in {"NaBH4", "NaBH4 (excess)"}:
        return None
    aldehydes = [c for c, _ in features.get("aldehyde", [])]
    ketones = [c for _, c, _, _ in features.get("ketone", [])]
    esters = [c for c, *_ in features.get("ester", [])]
    active = sorted(aldehydes + ketones)
    if not active:
        return None
    excess = key == "NaBH4 (excess)"
    plan = dict(aldehydes=aldehydes, ketones=ketones, esters=esters,
                extent="complete" if excess else "one event", preferred_sites=[],
                retained_esters=[], supported=False, reason="")
    if medium not in _MEDIA or (temperature is not None and not 0 <= temperature <= 30):
        plan["reason"] = "The mild comparison assumes alcohol or aqueous THF at 0–30 °C."
        return plan
    # Every oxygen must belong to a classified group. Reject anhydrides,
    # lactones, conjugated systems and activated alpha-keto esters.
    rings = mol.GetRingInfo().AtomRings()
    oxygens = [o for _, o in features.get("aldehyde", [])]
    oxygens.extend(o for _, _, o, _ in features.get("ketone", []))
    oxygens.extend(i for _, oxo, alkoxy, _ in features.get("ester", []) for i in (oxo, alkoxy))
    if (len(Chem.GetMolFrags(mol)) != 1 or not 1 <= len(active) <= 4
            or any(mol.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in aldehydes)
            or len(rings) > 1 or any(len(r) not in (5, 6, 7) for r in rings)
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or len(oxygens) != len(set(oxygens))
            or set(oxygens) != {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 8}
            or mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OC(=O)"))
            or any(mol.GetAtomWithIdx(i).IsInRing() for i in esters)
            or mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-C(=O)O"))
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
            != len(active) + len(esters)):
        plan["reason"] = ("Additional functionality, activation or substrate geometry lies outside "
                          "the simple carbonyl comparison.")
        return plan
    plan["supported"] = True
    plan["retained_esters"] = esters
    reasons = []
    if esters:
        reasons.append("Ester oxygen donates electron density into the carbonyl. Ordinary esters "
                       "usually survive mild borohydride treatment.")
    if excess:
        plan["preferred_sites"] = active
        reasons.append("Sufficient hydride can reduce every listed aldehyde and ketone. "
                       "No order or facial preference follows from that endpoint.")
    elif aldehydes and ketones:
        adjacent = [a for i in aldehydes for a in mol.GetAtomWithIdx(i).GetNeighbors()
                    if a.GetAtomicNum() == 6]
        if mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-C=O")):
            reasons.append("Adjacent carbonyls can change electrophilicity. The usual aldehyde-first "
                           "rule cannot resolve this competition.")
        elif any(a.GetDegree() >= 3 or a.GetHybridization() != Chem.HybridizationType.SP3
                 for a in adjacent):
            reasons.append("Branching or an adjacent pi system at the aldehyde makes the usual "
                           "aldehyde-first comparison unreliable. Neither site is ranked.")
        else:
            plan["preferred_sites"] = aldehydes
            reasons.append("An accessible aldehyde has fewer alkyl groups donating electron density "
                           "and shielding the carbonyl than a ketone. This favors initial attack, "
                           "not isolation of a partially reduced product.")
    elif len(active) == 1:
        plan["preferred_sites"] = active
        reasons.append("One reducible carbonyl site. Identifying the site does not choose a face.")
    else:
        reasons.append("Several sites of the same class can react. No first site is assigned.")
    plan["reason"] = " ".join(reasons)
    return plan
