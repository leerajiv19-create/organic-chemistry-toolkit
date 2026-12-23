"""Two ordered additions to an ester, or terminal epoxide opening after OH protection."""

import re

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbon_substitution import _DRY
from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._grignard_scope import _hydrocarbon_except

_LAC = "2 RLi then aqueous workup (lactone)"
_TBS = "TBS protection then mCPBA then RMgX then mild acid then TBAF"
_NAMES = {_LAC: "lactone double addition", _TBS: "protected alkenol extension"}
_RING = Chem.MolFromSmarts("[C;R](=O)@[OX2]")
_ESTER = Chem.MolFromSmarts("[#6]-[CX3](=O)-[OX2]-[CX4]")
_END = Chem.MolFromSmarts("[CH2]=[CH]-[CH2]")
_CHECK = {
    _LAC: rdChemReactions.ReactionFromSmarts(
        "[C:1](=[O:2])@[O:3].[C:4]-[Li].[C:5]-[Li]>>([C:1]([OH:2])([C:4])[C:5].[OH:3])"),
    _TBS: rdChemReactions.ReactionFromSmarts(
        "[CH2:1]=[CH:2].[C:3]-[Mg]-[Cl,Br,I]>>[CH2:1]([C:3])[CH:2]O"),
}


def _register(add, partners):
    add(_LAC, _NAMES[_LAC], "Opening a cyclic ester gives a keto alkoxide. A second RLi adds before workup.",
        "One saturated five- or six-membered lactone. Enter RLi once as Partner; the model uses two copies.",
        "O=C1OCCC1", _NAMES[_LAC])
    add(_TBS, _NAMES[_TBS], "Protect the alcohol, epoxidize, extend at the terminal carbon and remove the silyl group.",
        "One isolated terminal alkene and one primary or secondary alcohol. Dry between stages; net product only.",
        "OCCCC=C", _NAMES[_TBS])
    partners.update({_LAC: "C[Li]", _TBS: "C[Mg]Br"})


def _named(stages, donors, substrate=None):
    if len(stages) == 2 and stages[1] in {("h3o+",), ("mild acid",), ("aqueous workup",), ("h2o",)}:
        first = [s for s in stages[0] if s not in {"thf", "dry thf", "ether", "dry ether"}]
        if len(first) != 1 or len(stages[0]) > 2:
            return None
        units = r"(?:2(?:\.0+)?|two)\s*eq(?:uiv(?:alent)?)?s?\.?"
        dose = re.fullmatch(rf"(?:{units}\s+(?:of\s+)?(.+)|(.+?)(?:\s*\({units}\)|\s+{units}))", first[0])
        if dose:
            kind, partner = donors.get(dose[1] or dose[2], (None, None))
            medium = next((s for s in stages[0] if s != first[0]), "")
            if kind == "RLi":
                return _LAC, partner, medium
            if kind == "Grignard" and substrate is not None:
                # The generic profile also includes one- and three-donor paths.
                from .core import molecule
                m = molecule(substrate)
                site = m.GetSubstructMatch(_ESTER)
                if site and _hydrocarbon_except(m, site[2:4]) and not any(a.GetIsotope() for a in m.GetAtoms()):
                    return kind, partner, medium
    if (len(stages) == 5 and stages[0] in {("imidazole", "tbscl"), ("imidazoline", "tbscl"),
                                         ("imidazole", "tbdmscl"), ("imidazoline", "tbdmscl")}
            and stages[1] == ("mcpba",) and len(stages[2]) == 1
            and stages[3] in {("mild acid",), ("aqueous workup",)}
            and stages[4] in {("tbaf",), ("bu4n+", "f-"), ("tetrabutylammonium fluoride",)}):
        kind, partner = donors.get(stages[2][0], (None, None))
        if kind == "Grignard":
            return _TBS, partner, ""
    return None


def _sites(m, p, key):
    if any(len(Chem.GetMolFrags(g)) != 1 or g.GetStereoGroups()
           or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                  for a in g.GetAtoms()) for g in (m, p)):
        return None
    metal = "[Li;D1]" if key == _LAC else "[Mg;D2]-[Cl,Br,I;D1]"
    donor = p.GetSubstructMatch(Chem.MolFromSmarts("[CH3,CH2]-" + metal))
    if (not donor or any(a.GetAtomicNum() != 6 and a.GetIdx() not in donor for a in p.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in p.GetBonds())
            or p.GetRingInfo().NumRings() or any(a.GetDegree() > 2 for a in p.GetAtoms())
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return None
    oxygens = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 8]
    if key == _LAC:
        site = m.GetSubstructMatch(_RING)
        if (not site or len(oxygens) != 2 or m.GetRingInfo().NumRings() != 1
                or len(m.GetRingInfo().AtomRings()[0]) not in (5, 6)):
            return None
    else:
        end = m.GetSubstructMatch(_END)
        alcohol = m.GetSubstructMatch(Chem.MolFromSmarts("[OH]-[CH,CH2]"))
        if (not end or not alcohol or len(oxygens) != 1 or m.GetRingInfo().NumRings()
                or len(Chem.GetShortestPath(m, end[1], alcohol[1])) < 3):
            return None
        site = (*end[:2], alcohol[0])
    return {i: (int(i > 3), j) for i, j in enumerate((*site, *donor), 1)}


def _ledger(p, key):
    if key == _LAC:
        return Chem.MolToSmiles(p) + ".[OH3+].[OH3+]", ("[Li+]", "[Li+]", "O", "O")
    x = next(a.GetSymbol() for a in p.GetAtoms() if a.GetAtomicNum() in (17, 35, 53))
    ammonium = "CCCC[N+](CCCC)(CCCC)CCCC"
    return ("CC(C)(C)[Si](C)(C)Cl.OOC(=O)c1cccc(Cl)c1.[OH3+].[F-]." + ammonium,
            ("CC(C)(C)[Si](C)(C)F", "OC(=O)c1cccc(Cl)c1", "O", "[Cl-]", ammonium, f"[Mg+][{x}]"))


def _double(m, p, sites):
    c, o, leaving, donor, li = (sites[i][1] for i in range(1, 6))
    state = Chem.CombineMols(Chem.CombineMols(m, p), p)
    acid = state.GetNumAtoms()
    path = _Replay(Chem.CombineMols(state, Chem.MolFromSmiles("[OH3+].[OH3+]")), [acid, acid+1])
    for i in range(2):
        offset = m.GetNumAtoms() + i*p.GetNumAtoms()
        if i:
            path.step("Reform C=O and break the acyl–oxygen bond to open the ring",
                      (o, (o, c), .35), ((c, leaving), leaving, -.35))
        path.step("Add the second RLi to the ketone" if i else "Attack the lactone carbonyl with RLi",
                  ((offset+donor, offset+li), (offset+donor, c), .35), ((c, o), o, -.35))
    for i, atom in enumerate((o, leaving)):
        path.proton("Workup: protonate the alkoxide", acid+i, atom)
    return path


def _predict(m, p, key, medium, notes):
    sites = _sites(m, p, key)
    if not sites or medium not in _DRY:
        notes.append("Require isolated reactive sites, dry ether or THF and a straight-chain alkyl donor.")
        return []
    a, b, oxygen, donor, metal = (sites[i][1] for i in range(1, 6))
    if key == _LAC:
        path = _double(m, p, sites)
        product, = [s for s in Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".") if "C" in s]
        reason = f"Two copies of C[{donor}] add at acyl C[{a}]. O[{oxygen}] stays on the opened chain."
        stereo = "Identical new groups give no new stereocenter."
        notes.append("Two copies of Partner are consumed. Hydronium is reserved for workup; Li+ is formal.")
    else:
        n = m.GetNumAtoms()
        graph = Chem.RWMol(Chem.CombineMols(m, p))
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
        graph.AddBond(b, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
        graph.AddBond(a, n+donor, Chem.BondType.SINGLE)
        for idx in sorted((metal, sites[6][1]), reverse=True):
            graph.RemoveAtom(n+idx)
        Chem.SanitizeMol(graph)
        product = Chem.MolToSmiles(graph)
        reason = (f"Protect O[{oxygen}] to prevent quenching. Epoxidize C[{a}]=C[{b}]; partner C[{donor}] "
                  f"attacks terminal C[{a}]. Workup gives OH at C[{b}]; fluoride restores the original OH.")
        stereo = "Remote geometry retained. Both epoxidation faces possible; new OH configuration unspecified."
        notes.append("Assume complete silylation, isolation and drying before RMgX, mild workup and "
                     "fluoride cleavage. Net balance omits unchanged base; no elementary replay.")
    inputs, extras = _ledger(p, key)
    changes = {"organometal_stages": key, "net_inputs": inputs, "coproducts": extras}
    row = _row(product, _NAMES[key], _NAMES[key], reason, stereo, changes)
    row["sites"] = sites
    return [row]


def _endpoint(m, p, row, key):
    invalid = None, _NAMES[key], "Inconsistent donor, substrate sites or workup inventory."
    sites = _sites(m, p, key)
    if (not sites or row.sites != sites or row.template != _NAMES[key]
            or row.changes.get("organometal_stages") != key
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _ledger(p, key)):
        return invalid
    inputs = (m, p, p) if key == _LAC else (m, p)
    (graph,), = _CHECK[key].RunReactants(inputs)
    Chem.SanitizeMol(graph)
    return graph, _NAMES[key], "Checked donor multiplicity, attachment and retention of the original oxygen."


def _path(m, p, row):
    target, _, note = _endpoint(m, p, row, _LAC)
    if target is None or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note)
    path = _double(m, p, row.sites)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Double addition did not recover the diol and workup fragments.")
    return path.steps
