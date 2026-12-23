"""Carbonate-assisted intramolecular substitution of vicinal halo alcohols."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_BASE = "[O-]C(=O)[O-]"
_PAIR = Chem.MolFromSmarts("[OH]-[CX4]-[CH,CH2;X4]-[Cl,Br,I]")
_NAME = "halohydrin closure"
_KIND = "intramolecular SN2"


def _register(add):
    add("Na2CO3|sodium carbonate", _KIND,
        "A small amount of alkoxide can close onto a neighboring carbon bearing Cl, Br or I.",
        "One alcohol; primary or secondary displacement. Five- and six-membered rings require "
        "specified trans geometry. No rate, equilibrium or product ratio inferred.",
        "C[C@H](O)[C@H](Br)CC", _NAME)


def _pairs(m):
    from .chmc42 import _ring_face

    if (len(Chem.GetMolFrags(m)) != 1 or len(m.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))) != 1
            or any(a.GetAtomicNum() not in (6, 8, 17, 35, 53) or a.GetFormalCharge()
                   or a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return
    for o, a, b, x in m.GetSubstructMatches(_PAIR):
        if sum(n.GetAtomicNum() in (17, 35, 53) for n in m.GetAtomWithIdx(b).GetNeighbors()) != 1:
            continue
        if m.GetAtomWithIdx(b).IsInRing():
            rings = [ring for ring in m.GetRingInfo().AtomRings() if b in ring]
            if len(rings) != 1 or len(rings[0]) not in (5, 6) or a not in rings[0]:
                continue
            faces = _ring_face(m, rings[0], a, o), _ring_face(m, rings[0], b, x)
            if None in faces or faces[0] == faces[1]:
                continue
        yield o, a, b, x


def _extras(m, x):
    return "O=C([O-])O", f"[{m.GetAtomWithIdx(x).GetSymbol()}-]"


def _predict(m, medium, notes):
    from .planning import _reaction_outcomes

    pairs = {pair[:3]: pair[3] for pair in _pairs(m)}
    if not pairs or medium not in {"", "water", "aqueous", "h2o", "acetone", "dmf", "mecn", "acetonitrile"}:
        notes.append("Require a vicinal halohydrin with an accessible backside and a compatible medium.")
        return []
    notes.append("Alcohol deprotonation by carbonate is unfavorable. Model trapping of a small "
                 "alkoxide population by ring closure. Sodium spectators omitted; no subsequent opening.")
    rows = []
    for outcome in _reaction_outcomes(m, _NAME, explain=True)["ranked_outcomes"]:
        sites = outcome["why"]["changes"]["template_sites"]
        pair = tuple(sites[i][1] for i in (1, 2, 3))
        if pair not in pairs:
            continue
        x = pairs[pair]
        o, a, b = pair
        row = _row(outcome["products"][0], _KIND, _NAME,
                   f"O[{o}] displaces halide at adjacent C[{b}] to form a three-membered ether.",
                   f"Backside attack inverts C[{b}] if defined. C[{a}] retains its spatial arrangement.",
                   {"net_inputs": _BASE, "coproducts": _extras(m, x),
                    "formed_bonds": [(o, b)], "broken_bonds": [(o, "H"), (b, x)]})
        row["sites"] = {**sites, 6: (0, x)}
        rows.append(row)
    return rows


def _endpoint(m, row):
    """Use an independent graph edit, correcting the neighbor permutation at the SN2 site."""
    match = next((p for p in _pairs(m) if row.sites == {
        i: (0, j) for i, j in zip((1, 2, 3, 6), p)}), None)
    if (not match or row.template != _NAME or row.changes.get("net_inputs") != _BASE
            or row.changes.get("coproducts") != _extras(m, match[3])):
        return None, _KIND, "Invalid closure site or carbonate inventory."
    o, _, b, x = match
    graph = Chem.RWMol(m)
    neighbors = [n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors()]
    graph.GetAtomWithIdx(o).SetNumExplicitHs(0)
    graph.AddBond(o, b, Chem.BondType.SINGLE)
    graph.RemoveAtom(x)
    if (len(neighbors) - neighbors.index(x)) % 2:
        graph.GetAtomWithIdx(b - int(x < b)).InvertChirality()
    Chem.SanitizeMol(graph)
    return graph, _KIND, "Checked backside displacement and retained alcohol-carbon geometry."


def _path(m, row):
    expected, kind, note = _endpoint(m, row)
    if expected is None or row.mechanism != kind or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Inconsistent epoxide endpoint. " + note)
    o, b, x = (row.sites[i][1] for i in (1, 3, 6))
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_BASE)), [o])
    p.proton("Reversible proton transfer to carbonate gives alkoxide and bicarbonate", o, m.GetNumAtoms())
    p.step("Backside attack closes the epoxide as halide leaves",
           (o, (o, b), .35), ((b, x), x, -.35))
    # Map the former leaving ligand onto O, then invert in this neighbor order.
    order = [o if n.GetIdx() == x else n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors()]
    perm = [order.index(n.GetIdx()) for n in p.state.GetAtomWithIdx(b).GetNeighbors()]
    if sum(i > j for k, i in enumerate(perm) for j in perm[k+1:]) % 2 == 0:
        p.state.GetAtomWithIdx(b).InvertChirality()
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Epoxide, bicarbonate or halide mismatch.")
    return p.steps
