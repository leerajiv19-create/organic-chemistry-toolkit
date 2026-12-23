"""Conditional intramolecular iminium captures. Net endpoints only."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_MANNICH = "H2C=O, H+"
_REDUCTION = "H3O+ then NaBH3CN, H+"
_KEYS = {_MANNICH, _REDUCTION}
_NAMES = {
    _MANNICH: "intramolecular Mannich cyclization",
    _REDUCTION: "ketal hydrolysis then intramolecular reductive amination",
}
_INVENTORY = {
    _MANNICH: ("C=O", ("O",)),
    _REDUCTION: ("O.[H+].[H-]", ("OCCO", "O")),
}
_AMINE = Chem.MolFromSmarts("[CX4]-[NH;D2]-[CX4]")
_KETONE = Chem.MolFromSmarts("[CX4]-[CX3](=[OX1])-[CX4]")
_KETAL = Chem.MolFromSmarts("[CX4]-[C;D4]1(-[CX4])O[CH2][CH2]O1")
_REACTIONS = {
    _MANNICH: rdChemReactions.ReactionFromSmarts(
        "([NH:1].[CX4;!H0:2]-[C:3]=[O:4])>>[N;H0:1]-[CH2]-[C:2]-[C:3]=[O:4]"),
    _REDUCTION: rdChemReactions.ReactionFromSmarts(
        "([NH:1].[C:2]1O[CH2][CH2]O1)>>[N;H0:1]-[CH:2]"),
}


def _register(add):
    add(_MANNICH + "|HCHO, H+|CH2O, H+|formaldehyde, H+", _NAMES[_MANNICH],
        "A secondary amine and formaldehyde give a methylene iminium. A tethered "
        "ketone enol attacks its carbon, adding a methylene bridge.",
        "One acyclic dialkylamino ketone; five- to seven-membered closures only.",
        "CNCCC(C)=O", _NAMES[_MANNICH])
    add(_REDUCTION + "|1. H3O+ 2. NaBH3CN, H+|1) H3O+ 2) NaBH3CN, H+",
        _NAMES[_REDUCTION],
        "Hydrolyze the ethylene ketal first. The secondary amine captures the exposed "
        "ketone; cyanoborohydride reduces the cyclic iminium.",
        "One ethylene ketal and a tethered dialkylamine; five- to seven-membered closures.",
        "CC1(OCCO1)CCCCNC", _NAMES[_REDUCTION])


def _sites(m, key):
    """Return N, attacked substrate carbon, and carbonyl or glycol atom IDs."""
    if key not in _KEYS or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups():
        return []
    mannich = key == _MANNICH
    if (m.GetRingInfo().NumRings() != (0 if mannich else 1)
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
            != ([7, 8] if mannich else [7, 8, 8])):
        return []
    amine = m.GetSubstructMatch(_AMINE)
    group = m.GetSubstructMatch(_KETONE if mannich else _KETAL)
    if not amine or not group:
        return []
    n, center = amine[1], group[1]
    if any(a.GetAtomicNum() == 6 and a.GetHybridization() != Chem.HybridizationType.SP3
           and a.GetIdx() != center for a in m.GetAtoms()):
        return []
    if not mannich:
        return [(n, center, *group[3:])] if len(Chem.GetShortestPath(m, n, center)) in (5, 6, 7) else []
    return [(n, alpha, center, group[2]) for alpha in (group[0], group[3])
            if m.GetAtomWithIdx(alpha).GetTotalNumHs()
            and len(Chem.GetShortestPath(m, n, alpha)) + 1 in (5, 6, 7)]


def _predict(m, key, medium, temperature, notes):
    if medium not in {"", "water", "aqueous", "h2o"} or temperature is not None and temperature <= 0:
        notes.append("Assume liquid aqueous acid and mild conditions.")
        return []
    sites = _sites(m, key)
    if not sites:
        notes.append("Require one neutral secondary alkylamine and one matching ketone or "
                     "ethylene ketal with a five- to seven-membered closure.")
        return []
    if key == _MANNICH:
        notes.append("One formaldehyde supplies CH2; its O and net N-H and alpha H give water. "
                     "Acid catalyst omitted. Enol sites and intermolecular capture are unranked.")
    else:
        notes.append("Water hydrolyzes the ketal to ketone and ethylene glycol before reduction. "
                     "Assume adjustment to mildly acidic conditions. Count one formal H+ and "
                     "one hydride; omit sodium, boron residues and counterions. Condensation "
                     "returns water. Direct ketone reduction and intermolecular capture can compete.")
    notes.append("Net neutral free base after workup; proton exchanges and workup salts omitted. "
                 "No elementary replay or overall preference.")
    rows = []
    name = _NAMES[key]
    inputs, extras = _INVENTORY[key]
    for (product,) in _REACTIONS[key].RunReactants((m,)):
        target = product.GetAtomWithIdx(2 if key == _MANNICH else 1)
        site = next((s for s in sites if s[1] == target.GetIntProp("react_atom_idx")), None)
        if not site:
            continue
        sites.remove(site)  # symmetric glycol matches
        n, carbon, *rest = site
        if key == _MANNICH:
            target.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            target.SetNumExplicitHs(0)
            target.SetNoImplicit(False)
            bridge = m.GetNumAtoms()
            broken = [(bridge, bridge + 1)]
            formed = [(n, bridge), (carbon, bridge)]
            detail = f"Enol C[{carbon}] captures the methylene iminium on N[{n}]."
        else:
            broken = [(carbon, rest[0]), (carbon, rest[-1])]
            formed = [(n, carbon)]
            detail = f"N[{n}] closes onto unmasked ketone C[{carbon}] before hydride capture."
        Chem.SanitizeMol(product)
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        changes = {"iminium_closure": key, "broken_bonds": broken, "formed_bonds": formed,
                   "net_inputs": inputs, "coproducts": extras}
        row = _row(Chem.MolToSmiles(product), name, name, detail,
                   "No face assigned at the planar enol or iminium reaction site.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        rows.append(row)
    return rows


def _endpoint(m, row, key):
    """Rebuild by direct graph edits independently of the reaction SMARTS."""
    invalid = None, "", "Inconsistent iminium closure site, bond edits or inventory."
    site = next((s for s in _sites(m, key)
                 if row.sites == {i: (0, j) for i, j in enumerate(s, 1)}), None)
    edits = row.changes
    if (not site or row.template != _NAMES[key] or edits.get("iminium_closure") != key
            or (edits.get("net_inputs"), edits.get("coproducts")) != _INVENTORY[key]):
        return invalid
    n, carbon, *rest = site
    graph = Chem.RWMol(m)
    for idx in (n, carbon):
        atom = graph.GetAtomWithIdx(idx)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    if key == _MANNICH:
        bridge = graph.AddAtom(Chem.Atom(6))
        if (edits.get("broken_bonds") != [(bridge, bridge + 1)]
                or edits.get("formed_bonds") != [(n, bridge), (carbon, bridge)]):
            return invalid
        graph.AddBond(n, bridge, Chem.BondType.SINGLE)
        graph.AddBond(carbon, bridge, Chem.BondType.SINGLE)
    else:
        if (edits.get("broken_bonds") != [(carbon, rest[0]), (carbon, rest[-1])]
                or edits.get("formed_bonds") != [(n, carbon)]):
            return invalid
        graph.AddBond(n, carbon, Chem.BondType.SINGLE)
        for idx in sorted(rest, reverse=True):
            graph.RemoveAtom(idx)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAMES[key], "Checked ring connectivity and net ledger; no stepwise replay."
