"""Separate borohydride site selection from extent and facial selectivity."""

from rdkit import Chem


_MEDIA = {"", "meoh", "methanol", "ch3oh", "etoh", "ethanol", "ch3ch2oh",
          "thf/h2o"}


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
                retained_esters=[], retained_acetals=[], supported=False, reason="")
    if medium not in _MEDIA or (temperature is not None and not 0 <= temperature <= 30):
        plan["reason"] = "The mild comparison assumes alcohol or aqueous THF at 0–30 °C."
        return plan
    # Every oxygen must belong to a classified group. Reject anhydrides,
    # lactones, conjugated systems and activated alpha-keto esters.
    rings = mol.GetRingInfo().AtomRings()
    masks = features.get("acetal or ketal", ())
    protected = False
    if len(active) == len(masks) == 1 and not esters:
        left, center, right = masks[0]
        # Simple dialkyl or ethylene glycol masks, not orthoesters, enol
        # ethers or peroxides. The free carbonyl must be a distinct site.
        protected = (len(Chem.GetShortestPath(mol, active[0], center)) >= 3
                     and any(mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)) for pattern in (
                         "[CH3,CH2;!R]-[OX2;!R]-[CX4](-[OX2;!R]-[CH3,CH2;!R])-[#6]",
                         "[#6][CX4]1O[CH2][CH2]O1")))
    aryl_ester = (len(active) == len(esters) == 1 and len(rings) == 1
                  and mol.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
                  and mol.HasSubstructMatch(Chem.MolFromSmarts("c-C(=O)O[CH2,CH3]"))
                  and all(a.GetAtomicNum() in (6, 8) or (a.GetAtomicNum() in (9, 17)
                          and a.GetDegree() == 1 and a.GetNeighbors()[0].GetIsAromatic())
                          for a in mol.GetAtoms()))
    oxygens = [o for _, o in features.get("aldehyde", [])]
    oxygens.extend(o for _, _, o, _ in features.get("ketone", []))
    oxygens.extend(i for _, oxo, alkoxy, _ in features.get("ester", []) for i in (oxo, alkoxy))
    if protected:
        oxygens.extend((left, right))
    if (len(Chem.GetMolFrags(mol)) != 1 or not 1 <= len(active) <= 4
            or any(mol.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in aldehydes)
            or len(rings) > 1 or any(len(r) not in (5, 6, 7) for r in rings)
            or any((not aryl_ester and a.GetAtomicNum() not in (6, 8)) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or len(oxygens) != len(set(oxygens))
            or set(oxygens) != {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 8}
            or mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OC(=O)"))
            or any(mol.GetAtomWithIdx(i).IsInRing() for i in esters)
            or mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-C(=O)O"))
            or sum(b.GetBondType() != Chem.BondType.SINGLE and not ((aryl_ester or protected) and b.GetIsAromatic())
                   for b in mol.GetBonds())
            != len(active) + len(esters)):
        plan["reason"] = ("Additional functionality, activation or substrate geometry lies outside "
                          "the simple carbonyl comparison.")
        return plan
    plan["supported"] = True
    plan["retained_esters"] = esters
    reasons = []
    if protected:
        plan["retained_acetals"] = [center]
        reasons.append("The acetal has no carbonyl π bond. Mild borohydride reduces the free carbonyl "
                       "while the mask remains intact. Assume no acidic deprotection during workup.")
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
