"""Net terminal-alkene RCM candidates; no elementary Ru cycle or kinetic ranking."""

import re
from itertools import combinations, pairwise

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_RCM = "Grubbs II"
_DOUBLE = "Grubbs II double ring-closing metathesis"
_KEYS = {_RCM, _DOUBLE}
_NAME = "ring-closing metathesis"
_LABELS = {
    _RCM: "Grubbs II RCM|Grubbs II ring-closing metathesis|RCM|ring-closing metathesis",
    _DOUBLE: "Grubbs II double RCM|double RCM|double ring-closing metathesis",
}
_VINYL = Chem.MolFromSmarts("[CH2;D1]=[CH;D2]-[CX4]")
_AMIDE = Chem.MolFromSmarts("[NX3]-[CX3]=O")


def _register(add):
    for key, aliases in _LABELS.items():
        double = key == _DOUBLE
        add(f"{key}|{aliases}", _NAME,
            "Join the two tethered alkene CH carbons and release ethylene per closure. "
            "Removing ethylene can drive the equilibrium.",
            ("Two closures requested on a tetraene. " if double else
             "Diene or tetraene; partial and complete closures considered. ") +
            "Only terminal vinyl groups on saturated carbon and flexible 5–7 membered closures. "
            "Grubbs II assumed. Net connectivity only; oligomerization can compete.",
            "C=CCC(CC=C)(CC=C)CC=C" if double else "C=CCCCC=C", _NAME)


def _loading_key(reagent):
    """Resolve only registered Grubbs II labels with a positive substoichiometric suffix."""
    match = re.fullmatch(r"\s*(.+?)\s*\(\s*([0-9]{1,2}(?:\.[0-9]+)?|\.[0-9]+)\s*mol\s*%\s*\)\s*",
                         str(reagent), re.IGNORECASE)
    if not match or not 0 < float(match[2]) < 100:
        return None
    name = re.sub(r"[\s-]", "", match[1].casefold())
    for key, aliases in _LABELS.items():
        for label in (key, *aliases.split("|")):
            if label.startswith("Grubbs II") and name == re.sub(r"[\s-]", "", label.casefold()):
                return key
    return None


def _sites(m, key):
    if key not in _KEYS or len(Chem.GetMolFrags(m)) != 1:
        return ()
    amides = {n for n, _, _ in m.GetSubstructMatches(_AMIDE)}
    if any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
           or (a.GetAtomicNum() not in (6, 8, 9, 17) and a.GetIdx() not in amides)
           for a in m.GetAtoms()):
        return ()
    sites = tuple((end, ch) for end, ch, _ in m.GetSubstructMatches(_VINYL))
    if len(sites) not in ((4,) if key == _DOUBLE else (2, 4)):
        return ()
    # Don't silently ignore other metathesis partners or cumulenes.
    vinyl = {m.GetBondBetweenAtoms(*pair).GetIdx() for pair in sites}
    for b in m.GetBonds():
        elements = {b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()}
        if 6 not in elements:
            return ()
        if b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC) or b.GetIdx() in vinyl:
            continue
        if b.GetBondType() != Chem.BondType.DOUBLE or elements != {6, 8}:
            return ()
    return sites


def _rings(m, closures):
    # Count retained atoms, including both CH ends. Avoid highly strained small
    # rings and larger rings needing a separate conformational and E/Z model.
    used, sizes = set(), []
    for _, a, _, b in closures:
        path = Chem.GetShortestPath(m, a, b)
        if (not 5 <= len(path) <= 7 or len(used.intersection(path)) > 1
                or any(m.GetBondBetweenAtoms(i, j).IsInRing() for i, j in pairwise(path))):
            return ()
        used.update(path)
        sizes.append(len(path))
    return tuple(sizes)


def _predict(m, key, medium, temperature, notes):
    sites = _sites(m, key)
    if (not sites or medium not in {"", "toluene", "ch2cl2", "dcm", "dichloromethane", "benzene"}
            or temperature is not None and not 0 <= temperature <= 110):
        notes.append("Use a neutral terminal diene or tetraene (double RCM requires four vinyl groups), "
                     "without free amines or other unsaturation except carbonyls and arenes. "
                     "Model range: 0–110 °C in toluene, benzene or dichloromethane.")
        return []
    pairs = [x + y for x, y in combinations(sites, 2)]
    plans = [(pair,) for pair in pairs] if key == _RCM else []
    plans.extend((x, y) for x, y in combinations(pairs, 2) if set(x).isdisjoint(y))
    rows = {}
    for plan in plans:
        sizes = _rings(m, plan)
        if not sizes:
            continue
        product = Chem.RWMol(m)
        for _, a, _, b in plan:
            product.AddBond(a, b, Chem.BondType.DOUBLE)
        atoms = sum(plan, ())
        for end in sorted(atoms[::2], reverse=True):
            product.RemoveAtom(end)
        Chem.SanitizeMol(product)
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        smiles = Chem.MolToSmiles(product)
        if smiles in rows:
            continue
        row = _row(smiles, _NAME, _NAME,
                   "Retained tether atom count per ring: " + ", ".join(map(str, sizes)) +
                   ". No preference inferred from ring size alone.",
                   "Small-ring alkene geometry constrained; newly differentiated centers unassigned.",
                   {"metathesis": plan, "net_inputs": "", "coproducts": ("C=C",) * len(plan)})
        row["sites"] = {i: (0, idx) for i, idx in enumerate(atoms, 1)}
        rows[smiles] = row
    notes.append("Only 5–7 membered rings on acyclic tether bonds, disjoint or spiro for two closures. "
                 "Smaller rings are strained; larger rings need separate conformational and E/Z analysis. "
                 "Each closure releases one ethylene. No Ru intermediates or conversion modeled.")
    return list(rows.values())


_CHECK = {
    1: rdChemReactions.ReactionFromSmarts(
        "([CH2:1]=[CH:2].[CH2:3]=[CH:4])>>[CH:2]=[CH:4].[CH2:1]=[CH2:3]"),
    2: rdChemReactions.ReactionFromSmarts(
        "([CH2:1]=[CH:2].[CH2:3]=[CH:4].[CH2:5]=[CH:6].[CH2:7]=[CH:8])"
        ">>([CH:2]=[CH:4].[CH:6]=[CH:8]).[CH2:1]=[CH2:3].[CH2:5]=[CH2:7]"),
}


def _endpoint(row, m, key):
    """Independently reconstruct the endpoint and ethylenes by mapped intramolecular SMARTS."""
    invalid = None, _NAME, "Inconsistent RCM sites, ring sizes, extent or ethylene inventory."
    plan = row.changes.get("metathesis")
    if (not isinstance(plan, tuple) or len(plan) not in _CHECK or row.template != _NAME
            or key == _DOUBLE and len(plan) != 2
            or row.changes.get("net_inputs") != ""
            or row.changes.get("coproducts") != ("C=C",) * len(plan)
            or any(not isinstance(pair, tuple) or len(pair) != 4 for pair in plan)):
        return invalid
    atoms = sum(plan, ())
    sites = _sites(m, key)
    if (any(type(i) is not int for i in atoms) or len(set(atoms)) != len(atoms)
            or any(site not in sites for site in zip(atoms[::2], atoms[1::2]))
            or row.sites != {i: (0, idx) for i, idx in enumerate(atoms, 1)}
            or not _rings(m, plan)):
        return invalid
    for product, *gas in _CHECK[len(plan)].RunReactants((m,)):
        source = {a.GetIntProp("old_mapno"): a.GetIntProp("react_atom_idx")
                  for part in [product, *gas] for a in part.GetAtoms() if a.HasProp("old_mapno")}
        if any(source.get(i) != idx for i, idx in enumerate(atoms, 1)):
            continue
        Chem.SanitizeMol(product)
        if tuple(Chem.MolToSmiles(g) for g in gas) == row.changes["coproducts"]:
            return Chem.MolFromSmiles(Chem.MolToSmiles(product)), _NAME, (
                "Checked ring alkene connectivity and one ethylene per closure, not the catalytic cycle.")
    return invalid
