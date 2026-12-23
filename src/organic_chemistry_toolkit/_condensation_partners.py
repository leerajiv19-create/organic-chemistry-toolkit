"""Net cyclic acetal protection, acid activation and peptide coupling."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row
from ._carbonyl_names import _aldehyde

_ACETAL = "aldehyde/TsOH"
_AMIDE = "DCC coupling"
_ACTIVE = "2-chloropyridinium activation with Et3N"
_NAMES = {_ACETAL: "vicinal diol protection", _AMIDE: "activated acid coupling",
          _ACTIVE: "acyloxypyridinium formation"}
_PYRIDINIUM = "C[n+]1ccccc1Cl"
_ACIDS = {"n-acetylglycine": "CC(=O)NCC(=O)O"}
_SIDES = {"alanine": "C", "valine": "C(C)C", "leucine": "CC(C)C", "phenylalanine": "Cc1ccccc1"}
_ESTERS = {}
for _ester, _alkyl in (("methyl", "C"), ("ethyl", "CC")):
    _ESTERS[f"glycine {_ester} ester"] = "NCC(=O)O" + _alkyl
    for _name, _side in _SIDES.items():
        for _prefix, _alpha in (("", "C"), ("d-", "[C@H]"), ("l-", "[C@@H]")):
            _ESTERS[f"{_prefix}{_name} {_ester} ester"] = f"N{_alpha}({_side})C(=O)O{_alkyl}"
for _hand, _tag in (("d", "@"), ("l", "@@")):
    for _name, _side in _SIDES.items():
        _ACIDS[f"n-acetyl-{_hand}-{_name}"] = f"CC(=O)N[C{_tag}H]({_side})C(=O)O"

_CHECK = {
    _ACTIVE: rdChemReactions.ReactionFromSmarts(
        "[C:1](=[O:2])[OH:3].[n+:4]:[c:5]-Cl>>[C:1](=[O:2])[O;H0:3]-[c:5]:[n+:4]"),
    _ACETAL: rdChemReactions.ReactionFromSmarts(
        "[OH:1]-[C:2]-[C:3]-[OH:4].[CH:5]=O>>[O;H0:1]1[C:2][C:3][O;H0:4][CH:5]1"),
    _AMIDE: rdChemReactions.ReactionFromSmarts("[NH2:1].[C:2](=[O:3])[OH]>>[NH:1][C:2]=[O:3]"),
}


def _register(add, partners):
    add(_ACTIVE, _NAMES[_ACTIVE],
        "Base gives a carboxylate. It attacks the carbon next to pyridinium nitrogen; "
        "chloride leaves, restoring aromaticity and forming an active ester.",
        "First intermediate only. Use a monocarboxylic acid and 2-chloro-1-methylpyridinium "
        "without its counterion. A tethered alcohol may subsequently cyclize.",
        "O=C(O)CCCCCO", _NAMES[_ACTIVE])
    partners[_ACTIVE] = _PYRIDINIUM
    add(_ACETAL, _NAMES[_ACETAL], "Two neighboring OH groups trap an aldehyde as a cyclic acetal.",
        "Acid catalysis with water removal; cis geometry required on a small ring.",
        "OCCO", _NAMES[_ACETAL])
    add(_AMIDE, _NAMES[_AMIDE], "DCC activates an acid; the free amine attacks to form an amide.",
        "Free amino ester plus an N-acyl or N-Boc amino acid. No guarantee against epimerization.",
        "NCC(=O)OC", _NAMES[_AMIDE])
    partners.update({_ACETAL: "CCC=O", _AMIDE: _ACIDS["n-acetyl-l-alanine"]})


def _coupling(tokens, partners):
    if len(tokens) in (2, 3) and "dcc" in tokens and (len(tokens) == 2 or "thf" in tokens):
        for name in tokens:
            if name in partners:
                return _AMIDE, partners[name], "THF" if len(tokens) == 3 else ""


def _named(tokens):
    if len(tokens) == 2 and set(tokens) & {"et3n", "triethylamine"}:
        for name in tokens:
            if name in {"2-chloro-1-methylpyridinium", "2-chloro-n-methylpyridinium"}:
                return _ACTIVE, _PYRIDINIUM, ""
    if len(tokens) == 2 and set(tokens) & {"tsoh", "ptsa", "p-tsoh", "p-toluenesulfonic acid"}:
        for name in tokens:
            if partner := _aldehyde(name):
                return _ACETAL, Chem.CanonSmiles(partner), ""
    return _coupling(tokens, _ACIDS)


def _site(m, p, key):
    from .chmc42 import _ring_face

    if key == _ACTIVE:
        acid = m.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)[OH]"))
        if (len(acid) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
                or Chem.MolToSmiles(p) != Chem.CanonSmiles(_PYRIDINIUM)
                or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                       or a.GetAtomMapNum() or a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())):
            return None
        if any(a.GetAtomicNum() == 8 and a.GetIdx() not in acid[0]
               and (a.GetTotalNumHs() != 1 or a.GetNeighbors()[0].GetHybridization() != Chem.HybridizationType.SP3)
               for a in m.GetAtoms()):
            return None
        return (acid[0][-1],), p.GetSubstructMatch(Chem.MolFromSmarts("c-Cl"))
    if any(len(Chem.GetMolFrags(x)) != 1 or x.GetStereoGroups()
           or any(a.GetFormalCharge() or a.GetAtomMapNum() or a.GetIsotope()
                  or a.GetNumRadicalElectrons() for a in x.GetAtoms()) for x in (m, p)):
        return None
    if key == _AMIDE:
        amino = m.GetSubstructMatch(Chem.MolFromSmarts("[NH2][CH,CH2]C(=O)O[CX4]"))
        acid = p.GetSubstructMatch(Chem.MolFromSmarts(
            "[$(C),$(OC(C)(C)C)]C(=O)[NH][CH,CH2][C](=O)[OH]"))
        if not amino or not acid:
            return None
        # Permit one serine-like side-chain alcohol, not a second acid or free amine.
        allowed = set(acid)
        for match in p.GetSubstructMatches(Chem.MolFromSmarts("[CH]-[CH2]-[OH]")):
            if match[0] == acid[-4]:
                allowed.add(match[-1])
        if any(a.GetAtomicNum() != 6 and a.GetIdx() not in indices
               for mol, indices in ((m, amino), (p, allowed)) for a in mol.GetAtoms()):
            return None
        return (amino[0],), (acid[-3], acid[-1])
    diol = m.GetSubstructMatch(Chem.MolFromSmarts("[OH][CX4][CX4][OH]"))
    aldehyde = p.GetSubstructMatch(Chem.MolFromSmarts("[CH]=O"))
    if (not diol or not aldehyde or len(m.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))) != 2
            or any(a.GetAtomicNum() not in (6, 8) for x in (m, p) for a in x.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in p.GetAtoms()) != 1
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    o, a, b, other = diol
    if m.GetBondBetweenAtoms(a, b).IsInRing():
        rings = [r for r in m.GetRingInfo().AtomRings() if a in r and b in r]
        if len(rings) != 1 or len(rings[0]) not in (5, 6):
            return None
        face = _ring_face(m, rings[0], a, o)
        if face is None or face != _ring_face(m, rings[0], b, other):
            return None
    return (o, other), aldehyde


def _ledger(key):
    if key == _ACTIVE:
        return "CCN(CC)CC", ("CC[NH+](CC)CC", "[Cl-]")
    if key == _AMIDE:
        return "C1CCCCC1N=C=NC1CCCCC1", ("O=C(NC1CCCCC1)NC1CCCCC1",)
    return "", ("O",)


def _predict(m, p, key, medium, notes):
    site = _site(m, p, key)
    if not site or medium not in {"", "thf", "toluene", "dcm", "ch2cl2", "benzene"}:
        notes.append("Require compatible dry conditions and a single supported pair of functional groups.")
        return []
    atoms, (c, o) = site
    offset = m.GetNumAtoms()
    graph = Chem.RWMol(Chem.CombineMols(m, p))
    for i in atoms:
        atom = graph.GetAtomWithIdx(i)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        graph.AddBond(i, offset+c, Chem.BondType.SINGLE)
    graph.RemoveAtom(offset+o)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    inputs, extras = _ledger(key)
    changes = {"condensation_partner": key, "net_inputs": inputs, "coproducts": extras,
               "formed_bonds": [((0, i), (1, c)) for i in atoms]}
    if key == _ACTIVE:
        reason = f"Carboxylate O[{atoms[0]}] replaces chloride at partner C[{c}]. Stop at activation."
        stereo = "No carbon stereocenter is attacked. The pyridinium counterion is omitted."
    elif key == _AMIDE:
        reason = f"Free amine N[{atoms[0]}] attacks activated partner C[{c}]; DCC gives dicyclohexylurea."
        if p.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OH]")):
            notes.append("Free side-chain OH can compete for acylation. Showing the peptide branch only.")
        stereo = "No alpha bond is broken. Retention is drawn, but activation can cause epimerization."
    else:
        reason = f"O[{atoms[0]}] and O[{atoms[1]}] bond to partner C[{c}], releasing water."
        stereo = "Existing C–O bonds retain configuration. No new acetal face selected."
    notes.append("Net endpoint only. " + stereo)
    row = _row(Chem.MolToSmiles(graph), _NAMES[key], _NAMES[key], reason, stereo, changes)
    row["sites"] = {i: (int(i > len(atoms)), j) for i, j in enumerate((*atoms, c, o), 1)}
    return [row]


def _endpoint(m, p, row, key):
    invalid = None, "", "Inconsistent condensation site, inventory or partner."
    site = _site(m, p, key)
    if not site or row.template != _NAMES[key] or row.changes.get("condensation_partner") != key:
        return invalid
    atoms, (c, o) = site
    if (row.sites != {i: (int(i > len(atoms)), j) for i, j in enumerate((*atoms, c, o), 1)}
            or row.changes.get("formed_bonds") != [((0, i), (1, c)) for i in atoms]
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _ledger(key)):
        return invalid
    graph, = _CHECK[key].RunReactants((m, p))[0]
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAMES[key], "Checked partner attachment and retained configurations."
