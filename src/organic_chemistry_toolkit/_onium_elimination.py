"""One Hofmann elimination of a preformed tetraalkylammonium hydroxide."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "quaternary ammonium hydroxide, heat"
_KIND = "Hofmann E2"
_NAME = "Hofmann elimination"
_BASE = "[OH-]"


def _register(add):
    add(_KEY, _KIND,
        "Hydroxide removes a beta hydrogen as the C–N bond breaks and the alkene forms.",
        "Enter the preformed tetraalkylammonium cation alone. Heat is assumed. "
        "Simple chains and isolated five- or six-membered rings; one elimination only.",
        "CC([N+](C)(C)C)CC", _NAME)


def _sites(m):
    from .chmc42 import _ring_face

    ns = [a for a in m.GetAtoms() if a.GetAtomicNum() == 7]
    if (len(ns) != 1 or len(Chem.GetMolFrags(m)) != 1 or ns[0].GetDegree() != 4
            or any(a.GetAtomicNum() not in (6, 7, 8) or a.GetFormalCharge() != int(a.GetAtomicNum() == 7)
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in m.GetAtoms())
            or any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in ns[0].GetNeighbors())):
        return
    n = ns[0].GetIdx()
    oxygens = [a for a in m.GetAtoms() if a.GetAtomicNum() == 8]
    if oxygens:
        ketone = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]"))
        if len(oxygens) != 1 or not ketone or len(Chem.GetShortestPath(m, n, ketone[1])) < 5:
            return
    rings = m.GetRingInfo().AtomRings()
    for alpha in ns[0].GetNeighbors():
        a = alpha.GetIdx()
        for beta in alpha.GetNeighbors():
            b = beta.GetIdx()
            if b == n or not beta.GetTotalNumHs() or beta.GetHybridization() != Chem.HybridizationType.SP3:
                continue
            local = [r for r in rings if a in r or b in r]
            if local:
                ring = local[0]
                if len(local) > 1 or len(ring) not in (5, 6):
                    continue
                # Exocyclic C–N cleavage with an endocyclic alkene requires
                # a trans H. A substituted beta carbon has only one H.
                if a in ring and b in ring and n not in ring and beta.GetTotalNumHs() == 1:
                    x = next(i.GetIdx() for i in beta.GetNeighbors() if i.GetIdx() not in ring)
                    face = _ring_face(m, ring, a, n)
                    if face is None or face != _ring_face(m, ring, b, x):
                        continue
            yield n, a, b


def _sense(atom, across, lost, ref):
    # Compare local tetrahedra in (across, leaving ligand, reference, other)
    # order. An implicit H is last in RDKit's neighbor order.
    order = [i.GetIdx() for i in atom.GetNeighbors()] + [None] * atom.GetTotalNumHs()
    perm = [order.index(i) for i in (across, lost, ref)]
    perm.append(6 - sum(perm))
    odd = sum(x > y for j, x in enumerate(perm) for y in perm[j+1:]) % 2
    return bool(odd) != (atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)


def _geometries(m, site, graph):
    n, a, b = site
    bond = graph.GetBondBetweenAtoms(a, b)
    if (bond.IsInRing() or not any(info.type == Chem.StereoType.Bond_Double
                                   and info.centeredOn == bond.GetIdx()
                                   for info in Chem.FindPotentialStereo(graph))):
        return {None: ()}
    alpha, beta = m.GetAtomWithIdx(a), m.GetAtomWithIdx(b)
    refs = [next(i.GetIdx() for i in atom.GetNeighbors() if i.GetIdx() not in site)
            for atom in (alpha, beta)]
    if alpha.GetChiralTag() and beta.GetChiralTag():
        # With N and H anti, equal local senses place the references cis.
        cis = _sense(alpha, b, n, refs[0]) == _sense(beta, a, None, refs[1])
        options = ["cis" if cis else "trans"]
    elif m.GetBondBetweenAtoms(n, a).IsInRing():
        return {None: ()}  # Ring opening alone does not specify the conformer.
    else:
        options = ["cis", "trans"]
    if bond.GetBeginAtomIdx() != a:
        refs.reverse()
    return {choice: refs for choice in options}


def _orient(graph, site, geometry, refs):
    if geometry:
        bond = graph.GetBondBetweenAtoms(*site[1:])
        bond.SetStereoAtoms(*refs)
        bond.SetStereo(Chem.BondStereo.STEREOCIS if geometry == "cis" else Chem.BondStereo.STEREOTRANS)
        Chem.SetDoubleBondNeighborDirections(graph)


def _flow(m, site):
    n, a, b = site
    o = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_BASE)), [b])
    h = p.hydrogen(b)
    p.step("Hofmann E2: hydroxide takes beta H as C=C forms and the C–N pair returns to N",
           (o, (o, h), .35), ((b, h), (b, a), -.35), ((a, n), n, .35))
    for i in site:
        p.state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return p


def _split(graph, a):
    indices = []
    parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=indices)
    main = next(i for i, ids in enumerate(indices) if a in ids)
    return parts[main], tuple(Chem.MolToSmiles(part) for i, part in enumerate(parts) if i != main)


def _predict(m, medium, temperature, notes):
    sites = list(_sites(m))
    if (not sites or medium not in {"", "aqueous", "water", "h2o"}
            or temperature is not None and temperature <= 25):
        notes.append("Require heat, a preformed tetraalkylammonium cation and an accessible beta H.")
        return []
    notes.append("Hydroxide is supplied separately. One anti elimination is modeled; "
                 "ring opening keeps the tertiary amine tethered. No substitution or syn pathway ranked.")
    rows = {}
    for site in sites:
        n, a, b = site
        graph = Chem.RemoveHs(_flow(m, site).state)
        for geometry, refs in _geometries(m, site, graph).items():
            variant = Chem.Mol(graph)
            _orient(variant, site, geometry, refs)
            product, extras = _split(variant, a)
            smiles = Chem.MolToSmiles(product)
            changes = {"net_inputs": _BASE, "coproducts": ("O",), "onium_elimination": site,
                       "broken_bonds": [(a, n), (b, "H")], "bond_order_changes": [(a, b, 1, 2)],
                       "reference_geometry": geometry}
            row = _row(smiles, _KIND, _NAME,
                       f"Remove H from C[{b}] and break C[{a}]–N[{n}]. " +
                       ("Ring opening gives an aminoalkene." if len(extras) == 1 else
                        f"Tertiary amine coproduct: {extras[0]}."),
                       "Anti beta H required. " + (f"Reference atoms {refs} are {geometry}."
                                                   if geometry else "No independent E/Z assignment."),
                       changes)
            row["products"] = (smiles, *(s for s in extras if s != "O"))
            row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
            rows.setdefault((smiles, extras), row)
    # Require agreement between beta-H accessibility and alkene substitution.
    # Do not let an atom index resolve tied sites, geometry or conjugation.
    # Check the local elimination environment, not remote aromatic rings.
    local = {j for site in sites for i in site for j in [i, *(a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors())]}
    if (len(rows) > 1 and not any(a.GetIsotope() for a in m.GetAtoms())
            and all(m.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3 for i in local)):
        scores = [(m.GetAtomWithIdx(b).GetDegree(),
                   m.GetAtomWithIdx(a).GetDegree() + m.GetAtomWithIdx(b).GetDegree())
                  for _, a, b in (r["changes"]["onium_elimination"] for r in rows.values())]
        for i, row in enumerate(rows.values()):
            degree, substitution = scores[i]
            if not all(degree < d and substitution < s for j, (d, s) in enumerate(scores) if i != j):
                continue
            row["within"] = 1
            notes.append("Hofmann tendency: prefer the less crowded beta site giving the less "
                         "substituted alkene. No ratio inferred.")
            break
    if len(rows) > 1 and not any(r["within"] for r in rows.values()):
        notes.append("No unique Hofmann preference: tied sites, competing effects or unresolved geometry.")
    return list(rows.values())


def _endpoint(m, row):
    """Independently construct the organic fragments without electron replay."""
    invalid = None, _KIND, "Inconsistent Hofmann site, geometry or hydroxide inventory."
    site = row.changes.get("onium_elimination")
    if (row.template != _NAME or site not in list(_sites(m))
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("net_inputs") != _BASE or "reference_geometry" not in row.changes):
        return invalid
    n, a, b = site
    if (row.changes.get("broken_bonds") != [(a, n), (b, "H")]
            or row.changes.get("bond_order_changes") != [(a, b, 1, 2)]):
        return invalid
    graph = Chem.RWMol(m)
    graph.RemoveBond(a, n)
    graph.GetAtomWithIdx(n).SetFormalCharge(0)
    graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
    graph.GetAtomWithIdx(b).SetNumExplicitHs(m.GetAtomWithIdx(b).GetTotalNumHs() - 1)
    for i in site:
        graph.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(graph)
    geometry = row.changes.get("reference_geometry")
    options = _geometries(m, site, graph)
    if geometry not in options:
        return invalid
    _orient(graph, site, geometry, options[geometry])
    _, amine = _split(graph, a)
    if row.changes.get("coproducts") != ("O",) or row.products[1:] != amine:
        return invalid
    return graph, _KIND, "Checked beta-H loss, C=C formation, neutral tertiary amine and water."


def _path(m, row):
    expected, kind, note = _endpoint(m, row)
    if (expected is None or row.mechanism != kind
            or Chem.CanonSmiles(".".join(row.products)) != Chem.MolToSmiles(expected)):
        raise ValueError("Inconsistent Hofmann endpoint. " + note)
    site = row.changes["onium_elimination"]
    p = _flow(m, site)
    geometry = row.changes["reference_geometry"]
    refs = _geometries(m, site, Chem.RemoveHs(p.state))[geometry]
    _orient(p.state, site, geometry, refs)
    if not p.matches(row.products[0], (*row.products[1:], *row.changes["coproducts"])):
        raise ValueError("Hofmann replay did not recover the complete product inventory.")
    return p.steps
