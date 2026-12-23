"""Aqueous-base equilibria: retro-aldol replay and net sugar interconversion."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_RETRO = "aqueous retro-aldol, heat"
_SUGAR = "aqueous base sugar isomerization"
_KEYS = {_RETRO, _SUGAR}
_NAMES = {_RETRO: "retro-aldol cleavage", _SUGAR: "sugar enediol equilibrium"}
_LIMIT = ("Open-chain, unbranched C4-C7 aldoses and 2-ketoses only. One C1-C2 "
          "enediol cycle, plus C3 epimerization via C2-C3 for an initial ketose. "
          "Includes return to the starting sugar; excludes 3-ketoses, repeated "
          "cycles, ring forms and degradation. No preference assigned.")
_ALDOL = Chem.MolFromSmarts("[OX1]=[CX3]-[CX4]-!@[CX4]-[OH1]")
_CLEAVE = rdChemReactions.ReactionFromSmarts(
    "[O:1]=[C:2]-[C:3]-!@[C:4]-[OH:5]>>[O:1]=[C:2]-[C:3].[C:4]=[O;H0:5]")
_HEADS = {"aldose": "[CH](=[O])-[CH](-[OH])", "ketose": "[CH2](-[OH])-[C](=[O])"}
_CHAINS = {(n, kind): Chem.MolFromSmarts(head + "-[CH](-[OH])" * (n - 3) + "-[CH2]-[OH]")
           for n in range(4, 8) for kind, head in _HEADS.items()}
_CW = Chem.ChiralType.CHI_TETRAHEDRAL_CW
_CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CCW
_NONE = Chem.ChiralType.CHI_UNSPECIFIED


def _register(add):
    add(_RETRO + "|retro-aldol, aqueous base, heat", _NAMES[_RETRO],
        "The beta alkoxide forms C=O as the alpha-beta bond breaks to give an "
        "enolate. Water protonates the enolate, regenerating hydroxide.",
        "Heated aqueous base; one beta-hydroxy aldehyde or ketone with a non-ring "
        "cleavage bond and no other heteroatoms. Dehydration may compete.",
        "CC(=O)CC(O)(C)C", _NAMES[_RETRO])
    add(_SUGAR + "|aldose ketose isomerization, aqueous base", _NAMES[_SUGAR],
        "Base removes an adjacent carbon H. Proton exchange through an enediolate "
        "and enediol can shift the carbonyl or regenerate it from either face.",
        _LIMIT, "OCC(=O)[C@H](O)[C@@H](O)CO", _NAMES[_SUGAR])


def _site(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())):
        return None
    if key == _RETRO and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2:
        matches = m.GetSubstructMatches(_ALDOL)
        if len(matches) == 1:
            return "aldol", matches[0]
    if key == _SUGAR:
        for (n, kind), query in _CHAINS.items():
            if m.GetNumAtoms() == 2 * n and (indices := m.GetSubstructMatch(query)):
                return kind, indices
    return None


def _resolve(substrate, stages, medium):
    from .core import molecule

    aqueous = {("aqueous base",), ("basic aqueous solution",), ("h2o", "naoh"),
               ("h2o", "koh"), ("h2o", "oh-")}
    if medium in {"water", "aqueous", "h2o"}:
        aqueous.update({("naoh",), ("koh",), ("oh-",)})
    tokens = stages[0] if len(stages) == 1 else ()
    if tokens in aqueous and _site(molecule(substrate), _SUGAR):
        return _SUGAR
    heated = (len(stages) == 2 and stages[0] in aqueous and stages[1] == ("heat",)
              or tokens.count("heat") == 1 and tuple(t for t in tokens if t != "heat") in aqueous)
    if heated and _site(molecule(substrate), _RETRO):
        return _RETRO
    return None


def _states(kind):
    if kind == "aldol":
        return ("cleave",)
    if kind == "aldose":
        return ("C2@", "C2@@", "shift")
    return ("C3@", "C3@@", "C2@", "C2@@")


def _changes(key, kind, site, state):
    edits = {"base_equilibria": key, "outcome": state, "net_inputs": "", "coproducts": (),
             "broken_bonds": [], "bond_order_changes": []}
    if kind == "aldol":
        _, _, a, b, o = site
        edits.update(broken_bonds=[(a, b)], bond_order_changes=[(b, o, 1, 2)])
    elif state == "shift" or (kind == "ketose" and state.startswith("C2")):
        c1, o1, c2, o2 = site[:4]
        old, new = (2, 1) if kind == "aldose" else (1, 2)
        edits["bond_order_changes"] = [(c1, o1, old, new), (c2, o2, new, old)]
    return edits


def _chain_tag(m, site, i):
    """Local tetrahedral tag in preceding carbon, OH, next carbon, H order."""
    atom = m.GetAtomWithIdx(site[i])
    tag = atom.GetChiralTag()
    order = [a.GetIdx() for a in atom.GetNeighbors()]
    wanted = [site[i - 2], site[i + 1], site[i + 2]]
    if tag != _NONE and wanted not in [order[j:] + order[:j] for j in range(3)]:
        tag = _CW if tag == _CCW else _CCW
    return {_NONE: "C", _CCW: "[C@H]", _CW: "[C@@H]"}[tag]


def _sugar(m, site, state):
    # Rebuild along the chain so the face labels do not depend on input atom order.
    tail = [_chain_tag(m, site, i) for i in range(4, len(site) - 2, 2)]
    if state == "shift":
        head = "OCC(=O)"
    elif state.startswith("C3"):
        head = "OCC(=O)"
        tail[0] = f"[C{state[2:]}H]"
    else:
        head = f"O=C[C{state[2:]}H](O)"
    return Chem.CanonSmiles(head + "".join(t + "(O)" for t in tail) + "CO")


def _predict(m, key, medium, temperature, notes):
    if medium not in {"", "water", "h2o", "aqueous"}:
        notes.append("Require aqueous base.")
        return []
    if key == _RETRO and temperature is not None and temperature <= 25:
        notes.append("This retro-aldol profile requires heat.")
        return []
    source = _site(m, key)
    if not source:
        notes.append(_LIMIT if key == _SUGAR else
                     "Require one simple beta-hydroxy aldehyde or ketone with a non-ring cleavage bond.")
        return []
    kind, site = source
    name = _NAMES[key]
    if key == _RETRO:
        notes.append("Heated aqueous base: reversible cleavage; dehydration and readdition "
                     "can compete. No preference assigned.")
        (parts,) = _CLEAVE.RunReactants((m,))
        # Even a quaternary alpha center loses its configuration via the enolate.
        for atom in parts[0].GetAtoms():
            if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 3:
                atom.SetChiralTag(_NONE)
        for part in parts:
            Chem.SanitizeMol(part)
            Chem.AssignStereochemistry(part, cleanIt=True, force=True)
        products = tuple(Chem.MolToSmiles(p) for p in parts)
        reason = "Keep both carbonyl fragments together, including identical copies."
        stereo = "The beta center becomes planar; enolate protonation is not face-ranked."
    else:
        notes.append(_LIMIT)
        reason = "Reversible enediol protonation; no preference assigned."
        stereo = "Both configurations at the regenerated center; retain remote configurations."
    rows = []
    for state in _states(kind):
        if key == _SUGAR:
            products = (_sugar(m, site, state),)
        row = _row(products[0], name, name, reason, stereo, _changes(key, kind, site, state))
        row.update(products=products, sites={i: (0, j) for i, j in enumerate(site, 1)})
        rows.append(row)
    return rows


def _endpoint(m, row, key):
    """Independently edit the input graph, retaining remote neighbor order."""
    invalid = None, "", "Inconsistent aqueous-base site, state or inventory."
    source = _site(m, key)
    if not source:
        return invalid
    kind, site = source
    state = row.changes.get("outcome")
    if (row.template != _NAMES[key] or state not in _states(kind)
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes != _changes(key, kind, site, state)):
        return invalid
    graph = Chem.RWMol(m)
    if kind == "aldol":
        _, _, a, b, o = site
        graph.RemoveBond(a, b)
        graph.GetBondBetweenAtoms(b, o).SetBondType(Chem.BondType.DOUBLE)
        reset = (a, b, o)
    else:
        aldose = state.startswith("C2")
        for i in (0, 2):
            bond = graph.GetBondBetweenAtoms(site[i], site[i + 1])
            bond.SetBondType(Chem.BondType.DOUBLE if (i == 0) == aldose else Chem.BondType.SINGLE)
        reset = site[:4] if not state.startswith("C3") else site[4:6]
    for idx in reset:
        atom = graph.GetAtomWithIdx(idx)
        atom.SetChiralTag(_NONE)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    Chem.SanitizeMol(graph)
    if state.startswith("C"):
        i = 2 if state.startswith("C2") else 4
        center = graph.GetAtomWithIdx(site[i])
        center.SetChiralTag(_CCW)
        # Check the face against an oriented chiral substructure, independently
        # of the neighbor permutation used to write the prediction.
        prefix = "O=C" if i == 2 else "OCC(=O)"
        query = Chem.MolFromSmarts(prefix + f"[C{state[2:]}H](O)C")
        if not graph.HasSubstructMatch(query, useChirality=True):
            center.InvertChirality()
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAMES[key], "Checked net carbonyl positions, fragment inventory and local configurations."


def _path(m, row):
    from ._carbonyl_flow import _Replay

    target, name, note = _endpoint(m, row, _RETRO)
    if (target is None or row.mechanism != name
            or sorted(row.products) != sorted(Chem.MolToSmiles(target).split("."))):
        raise ValueError(note)
    o, c, alpha, beta, oh = (row.sites[i][1] for i in range(1, 6))
    base = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[OH-]")), [oh])
    p.proton("Hydroxide removes the beta alcohol proton", oh, base)
    p.step("Form the second carbonyl and release the enolate",
           (oh, (oh, beta), .35), ((beta, alpha), (alpha, c), -.35), ((c, o), o, .35))
    h = p.hydrogen(base)
    p.step("Protonate the enolate carbon and regenerate hydroxide",
           (o, (o, c), .35), ((c, alpha), (alpha, h), -.35), ((base, h), base, .35))
    if not p.matches(row.products[0], [row.products[1], "[OH-]"]):
        raise ValueError("Cleavage did not recover both carbonyl fragments and hydroxide.")
    return p.steps
