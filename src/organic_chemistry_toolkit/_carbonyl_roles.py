"""Competing isolated aliphatic carbonyls; net additions and reversible masking."""

import re

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbon_substitution import _DRY
from ._exam_workups import _row

_ADD = "1 RMgX then aqueous workup (keto aldehyde)"
_MASK = "glycol acetal then NaBH4 then hydrolysis"
_KEYS = {_ADD, _MASK}
_NAMES = {_ADD: "keto aldehyde monoaddition", _MASK: "protected ketone reduction"}
_DOSE = r"(?:1(?:\.0+)?|one)\s*eq(?:uiv(?:alent)?)?s?\.?"
_CHECK = {
    "aldehyde": rdChemReactions.ReactionFromSmarts(
        "[CH:1]=[O:2].[#6:3]-[Mg]-[Cl,Br,I]>>[CH:1]([OH:2])-[#6:3]"),
    "ketone": rdChemReactions.ReactionFromSmarts(
        "[C;H0:1]=[O:2].[#6:3]-[Mg]-[Cl,Br,I]>>[C:1]([OH:2])-[#6:3]"),
    "masked": rdChemReactions.ReactionFromSmarts("[C;H0:1]=[O:2]>>[CH:1][OH:2]"),
}


def _register(add, partners):
    add(_ADD, _NAMES[_ADD], "One equivalent of Grignard can add at either isolated carbonyl.",
        "Enter RMgX as Partner. Assume dry addition before aqueous protonation; no face selection.",
        "CC(=O)CCCC=O", _NAMES[_ADD])
    partners[_ADD] = "C[Mg]Br"
    add(_MASK, _NAMES[_MASK], "Mask the aldehyde as a cyclic acetal and reduce the exposed ketone.",
        "Conditional on isolation of the aldehyde monoacetal before NaBH4. Aqueous acid restores CHO.",
        "CC(=O)CCCC=O", _NAMES[_MASK])


def _clean(m):
    return (len(Chem.GetMolFrags(m)) == 1 and not m.GetStereoGroups()
            and not any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                        or a.GetAtomMapNum() for a in m.GetAtoms()))


def _pair(m):
    if (m is None or not _clean(m) or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 2
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return
    ald = m.GetSubstructMatch(Chem.MolFromSmarts("[CH;X3]=O"))
    ket = m.GetSubstructMatch(Chem.MolFromSmarts("[C;X3;H0]=O"))
    if ald and ket and len(Chem.GetShortestPath(m, ald[0], ket[0])) >= 4:
        return ald, ket


def _resolve(m, stages, donors):
    if len(stages) == 3 and stages[0] in {("ethylene glycol", "h+"), ("h+", "hoch2ch2oh")} and (
            stages[1:] == (("nabh4",), ("h3o+",)) and _pair(m)):
        return _MASK, None, ""
    if len(stages) != 2 or stages[1] not in {("h3o+",), ("aqueous workup",), ("h2o",)}:
        return
    solvents = [s for s in stages[0] if s.replace(" ", "") in _DRY]
    labels = [s for s in stages[0] if s not in solvents]
    if len(labels) != 1 or len(solvents) > 1:
        return
    match = re.fullmatch(rf"(?:{_DOSE}\s+(?:of\s+)?(.+)|(.+?)(?:\s*\({_DOSE}\)|\s+{_DOSE}))", labels[0])
    if match:
        kind, partner = donors.get(match[1] or match[2], (None, None))
        if kind == "Grignard" and _pair(m):
            return _ADD, partner, next(iter(solvents), "")


def _sites(m, partner, key):
    pair = _pair(m)
    if not pair:
        return {}
    ald, ket = pair
    base = {n: (0, i) for n, i in enumerate((*ald, *ket), 1)}
    if key == _MASK and partner is None:
        return {"masked": base}
    if key != _ADD or partner is None or not _clean(partner):
        return {}
    donor = partner.GetSubstructMatch(Chem.MolFromSmarts("[CH3,CH2,c]-[Mg;D2]-[Cl,Br,I;D1]"))
    if (not donor or any(a.GetAtomicNum() != 6 and a.GetIdx() not in donor[1:] for a in partner.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in partner.GetBonds())):
        return {}
    base.update({n: (1, i) for n, i in enumerate(donor, 5)})
    return {"aldehyde": base.copy(), "ketone": base}


def _ledger(partner, sites):
    if partner is None:
        # One B-H transfer; formal acid quench of the three remaining hydrides.
        return ("OCCO.[Na+].[BH4-].O.O.O.[OH3+]",
                ("OCCO", "[Na+]", "OB(O)O", "O", "[H][H]", "[H][H]", "[H][H]"))
    x = partner.GetAtomWithIdx(sites[7][1]).GetSymbol()
    return "[OH3+]", ("O", f"[Mg+][{x}]")


def _masked(m, sites):
    a, o, k, ox = (sites[n][1] for n in range(1, 5))
    n = m.GetNumAtoms()
    g = Chem.RWMol(Chem.CombineMols(m, Chem.MolFromSmiles("OCCO")))
    g.RemoveBond(a, o)
    for end in (n, n+3):
        g.AddBond(a, end, Chem.BondType.SINGLE)
    Chem.SanitizeMol(g)
    acetal, = [f for f in Chem.GetMolFrags(g, asMols=True) if f.GetNumAtoms() > 1]
    g.GetBondBetweenAtoms(k, ox).SetBondType(Chem.BondType.SINGLE)
    for end in (n, n+3):
        g.RemoveBond(a, end)
    g.AddBond(a, o, Chem.BondType.DOUBLE)
    Chem.SanitizeMol(g)
    product, = [f for f in Chem.GetMolFrags(g, asMols=True) if f.GetNumAtoms() == n]
    return Chem.MolToSmiles(product), Chem.MolToSmiles(acetal)


def _predict(m, partner, key, medium, temperature, notes):
    choices = _sites(m, partner, key)
    if not choices or medium not in (_DRY if key == _ADD else {""}):
        notes.append("Require one isolated aliphatic aldehyde and ketone, separate stages and "
                     "either a compatible dry Grignard addition or the stated glycol sequence.")
        return []
    stereo = "New alcohol configuration unspecified; no face preference."
    rows = []
    for role, sites in choices.items():
        inputs, extras = _ledger(partner, sites)
        changes = {"carbonyl_roles": role, "net_inputs": inputs, "coproducts": extras}
        if role == "masked":
            product, acetal = _masked(m, sites)
            reason = (f"Conditional on isolating aldehyde acetal {acetal} after water removal and "
                      "neutralization. Hydride attacks the free ketone; aqueous acid restores CHO.")
            notes.append("Acetal formation is reversible; ketal formation or incomplete protection "
                         "can alter the outcome. Open-chain representation; cyclic hemiacetals may "
                         "equilibrate. Glycol returns; excess B-H quench is formal. Net stages only.")
        else:
            n = m.GetNumAtoms()
            c, o = (sites[i][1] for i in ((1, 2) if role == "aldehyde" else (3, 4)))
            g = Chem.RWMol(Chem.CombineMols(m, partner))
            g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
            g.AddBond(c, n+sites[5][1], Chem.BondType.SINGLE)
            for i in sorted((sites[6][1], sites[7][1]), reverse=True):
                g.RemoveAtom(n+i)
            Chem.SanitizeMol(g)
            product = Chem.MolToSmiles(g)
            reason = f"Partner carbon adds to {role} C[{c}]; aqueous workup protonates the alkoxide."
        row = _row(product, _NAMES[key], _NAMES[key], reason, stereo, changes)
        row["sites"] = sites
        rows.append(row)
    if key == _ADD:
        notes.append("One equivalent under dry conditions before workup. Compare monoadditions only; "
                     "some double addition and unreacted substrate are possible. MgX+ is formal.")
        if _preference(m, partner, key, rows, medium, temperature):
            rows[0]["within"] = 1
    return rows


def _preference(m, partner, key, rows, medium, temperature):
    if (key != _ADD or medium not in _DRY or temperature is not None and not -78 <= temperature <= 30
            or len(rows) != 2 or {r["changes"].get("carbonyl_roles") for r in rows} != {"aldehyde", "ketone"}):
        return
    sites = _sites(m, partner, key).get("aldehyde")
    if not sites or any(len(r) < 5 for r in m.GetRingInfo().AtomRings()):
        return
    alpha = next(a for a in m.GetAtomWithIdx(sites[1][1]).GetNeighbors() if a.GetAtomicNum() == 6)
    linear = not partner.GetRingInfo().NumRings() and all(a.GetDegree() <= 2 for a in partner.GetAtoms())
    phenyl = partner.HasSubstructMatch(Chem.MolFromSmarts("[Mg]-c1[cH][cH][cH][cH][cH]1"))
    if (not alpha.GetTotalNumHs() or any(a.GetDegree() == 4 for a in alpha.GetNeighbors())
            or not (linear or phenyl)):
        return
    return ("For dry, limiting RMgX, the accessible aldehyde has one fewer electron-donating "
            "alkyl group and less crowding at C=O. Aldehyde attack is favored among single "
            "additions; ketone attack remains possible.")


def _endpoint(m, partner, row, key):
    """Independent net SMARTS; no reduction of CHO in the masked sequence."""
    role = row.changes.get("carbonyl_roles")
    sites = _sites(m, partner, key).get(role)
    if (not sites or row.sites != sites or row.template != _NAMES[key]
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _ledger(partner, sites)):
        return None, _NAMES.get(key, ""), "Inconsistent carbonyl role, sites or workup inventory."
    (graph,), = _CHECK[role].RunReactants((m,) if partner is None else (m, partner))
    Chem.SanitizeMol(graph)
    return graph, _NAMES[key], "Checked the attacked carbonyl and retention of the other C=O."
