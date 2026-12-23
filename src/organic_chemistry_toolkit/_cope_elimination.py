"""Peroxide oxidation of a tertiary amine followed by thermal syn elimination."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._onium_elimination import _orient, _sense, _split

_KEY = "H2O2 then heat"
_KIND = "Cope elimination"
_NAME = "amine oxide Cope elimination"
_PEROXIDE = "OO"


def _register(add):
    add(_KEY, _KIND,
        "Oxidize a tertiary amine to its N-oxide. On heating, oxide oxygen accepts a syn "
        "beta H through a five-membered transition state as the C–N bond breaks.",
        "One neutral trialkylamine; flexible chains or isolated five- and six-membered "
        "carbocycles. Same-face geometry is necessary but does not establish a rate.",
        "C[C@H]1CCCC[C@H]1N(C)C", _NAME)


def _sites(m):
    from .chmc42 import _ring_face

    amines = m.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H0]([CX4])([CX4])[CX4]"))
    if (len(amines) != 1 or len(Chem.GetMolFrags(m)) != 1
            or any(atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or atom.GetAtomMapNum()
                   or atom.GetAtomicNum() != (7 if atom.GetIdx() == amines[0][0] else 6)
                   for atom in m.GetAtoms())):
        return
    n, *arms = amines[0]
    for a in arms:
        for beta in m.GetAtomWithIdx(a).GetNeighbors():
            b = beta.GetIdx()
            if b == n or not beta.GetTotalNumHs() or beta.GetHybridization() != Chem.HybridizationType.SP3:
                continue
            rings = [r for r in m.GetRingInfo().AtomRings() if a in r or b in r]
            if rings:
                ring = rings[0]
                if len(rings) != 1 or len(ring) not in (5, 6):
                    continue
                if a in ring and b in ring:
                    if n in ring:
                        # An endocyclic N–C–C segment cannot be treated as a
                        # rotatable chain or as two exocyclic substituents.
                        continue
                    if beta.GetTotalNumHs() == 1:
                        x = next(i.GetIdx() for i in beta.GetNeighbors() if i.GetIdx() not in ring)
                        nitrogen = _ring_face(m, ring, a, n)
                        substituent = _ring_face(m, ring, b, x)
                        # The only H is opposite x, so x must be trans to N.
                        if None in (nitrogen, substituent) or nitrogen == substituent:
                            continue
            yield n, a, b


def _geometries(m, site, graph):
    """Syn loss puts like local tetrahedral senses on opposite alkene faces."""
    n, a, b = site
    bond = graph.GetBondBetweenAtoms(a, b)
    if bond.IsInRing() or not any(s.type == Chem.StereoType.Bond_Double
                                  and s.centeredOn == bond.GetIdx() for s in Chem.FindPotentialStereo(graph)):
        return {None: ()}
    alpha, beta = m.GetAtomWithIdx(a), m.GetAtomWithIdx(b)
    refs = [next(i.GetIdx() for i in atom.GetNeighbors() if i.GetIdx() not in site)
            for atom in (alpha, beta)]
    choices = ("cis", "trans")
    if alpha.GetChiralTag() and beta.GetChiralTag():
        same = _sense(alpha, b, n, refs[0]) == _sense(beta, a, None, refs[1])
        choices = ("trans" if same else "cis",)
    if bond.GetBeginAtomIdx() != a:
        refs.reverse()
    return {choice: refs for choice in choices}


def _flow(m, site):
    n, a, b = site
    o, w = m.GetNumAtoms(), m.GetNumAtoms() + 1
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_PEROXIDE)), [b, o])
    h = p.hydrogen(o)
    p.step("Formal peroxide oxygen transfer: amine oxide and water (proton transfer grouped)",
           (n, (n, o), .35), ((o, w), (w, h), -.35), ((o, h), o, .35))
    h = p.hydrogen(b)
    p.step("Thermal Cope elimination: oxide takes syn beta H as C=C forms and C–N breaks",
           (o, (o, h), .35), ((b, h), (b, a), -.35), ((a, n), n, .35))
    for i in site:
        p.state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return p


def _predict(m, medium, temperature, notes):
    if medium not in {"", "water", "h2o", "aqueous"} or temperature is not None and temperature <= 25:
        notes.append("Require peroxide oxidation followed by a separate heated stage.")
        return []
    rows = {}
    for site in _sites(m):
        n, a, b = site
        graph = Chem.RemoveHs(_flow(m, site).state)
        for geometry, refs in _geometries(m, site, graph).items():
            variant = Chem.Mol(graph)
            _orient(variant, site, geometry, refs)
            main, extras = _split(variant, a)
            alkene = Chem.MolToSmiles(main)
            o = m.GetNumAtoms()
            changes = {"cope_elimination": site, "net_inputs": _PEROXIDE, "coproducts": ("O",),
                       "formed_bonds": [(n, o), (o + 1, "H")],
                       "broken_bonds": [(o, o + 1), (a, n), (b, "H")],
                       "bond_order_changes": [(a, b, 1, 2)], "reference_geometry": geometry}
            row = _row(alkene, _KIND, _NAME,
                       f"N-oxide oxygen takes H from C[{b}] as C[{a}]–N[{n}] breaks. "
                       "The hydroxylamine forms together with the alkene.",
                       "Syn elimination requires N and beta H on the same face. " +
                       (f"Reference atoms {refs} are {geometry}." if geometry else
                        "No independent E/Z choice at this bond."), changes)
            row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
            row["products"] = (alkene, *(s for s in extras if s != "O"))
            rows.setdefault(row["products"], row)
    if not rows:
        notes.append("Require one neutral tertiary alkylamine and an accessible syn beta H. "
                     "Unresolved ring faces and endocyclic N–C–C paths are not assumed accessible.")
        return []
    notes.append("Peroxide transfer is formal, with water included. Heating then gives a concerted "
                 "five-membered syn elimination. Unresolved ring faces are excluded; no conformer "
                 "populations or competing site rates are inferred.")
    return list(rows.values())


def _endpoint(m, row):
    """Independently construct the alkene and hydroxylamine from the starting amine."""
    invalid = None, _KIND, "Inconsistent Cope site, syn geometry or oxidation inventory."
    site = row.changes.get("cope_elimination")
    if (row.template != _NAME or site not in list(_sites(m))
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("net_inputs") != _PEROXIDE or row.changes.get("coproducts") != ("O",)
            or "reference_geometry" not in row.changes):
        return invalid
    n, a, b = site
    o = m.GetNumAtoms()
    if (row.changes.get("formed_bonds") != [(n, o), (o + 1, "H")]
            or row.changes.get("broken_bonds") != [(o, o + 1), (a, n), (b, "H")]
            or row.changes.get("bond_order_changes") != [(a, b, 1, 2)]):
        return invalid
    graph = Chem.RWMol(m)
    graph.RemoveBond(a, n)
    oxygen = graph.AddAtom(Chem.Atom(8))
    graph.AddBond(n, oxygen, Chem.BondType.SINGLE)
    graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
    graph.GetAtomWithIdx(b).SetNumExplicitHs(m.GetAtomWithIdx(b).GetTotalNumHs() - 1)
    for i in site:
        graph.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(graph)
    geometry = row.changes["reference_geometry"]
    options = _geometries(m, site, graph)
    if geometry not in options:
        return invalid
    _orient(graph, site, geometry, options[geometry])
    _, hydroxylamine = _split(graph, a)
    if row.products[1:] != hydroxylamine:
        return invalid
    return graph, _KIND, "Checked syn beta-H loss, C=C formation, N–OH and water."


def _path(m, row):
    expected, kind, note = _endpoint(m, row)
    if (expected is None or row.mechanism != kind
            or Chem.CanonSmiles(".".join(row.products)) != Chem.MolToSmiles(expected)):
        raise ValueError("Inconsistent Cope endpoint. " + note)
    site = row.changes["cope_elimination"]
    p = _flow(m, site)
    geometry = row.changes["reference_geometry"]
    refs = _geometries(m, site, Chem.RemoveHs(p.state))[geometry]
    _orient(p.state, site, geometry, refs)
    if not p.matches(row.products[0], (*row.products[1:], *row.changes["coproducts"])):
        raise ValueError("Cope replay did not recover the alkene, hydroxylamine and water.")
    return p.steps
