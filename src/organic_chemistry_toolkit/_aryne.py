"""Amide capture of benzynes from simple, unactivated monohalobenzenes."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "NaNH2/NH3(l) (aryne)"
_KEYS = {_KEY}
_KIND = "elimination-addition"
_NAME = "benzyne amination"
_INPUTS = "[NH2-].[NH2-]"
_HALIDE = Chem.MolFromSmarts("[c]-[F,Cl,Br,I]")


def _register(add):
    add(_KEY + "|benzyne amination",
        _KIND, "Remove an ortho H and halide to form benzyne. Amide can attack either end.",
        "Liquid ammonia; one halogen on benzene with optional alkyl or methoxy groups. "
        "Requires an ortho H. Activated SNAr substrates are outside this model.",
        "Cc1cccc(Cl)c1", _NAME)


def _sites(m):
    rings = m.GetRingInfo().AtomRings()
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or len(rings) != 1 or len(rings[0]) != 6
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   for a in m.GetAtoms())
            or any(b.GetBondType() != (Chem.BondType.AROMATIC if b.IsInRing() else Chem.BondType.SINGLE)
                   for b in m.GetBonds())):
        return
    match = m.GetSubstructMatch(_HALIDE)
    if not match:
        return
    ipso, x = match
    # Positive scope excludes heteroarenes, additional halogens and SNAr activators.
    methoxy = {o for _, o, _ in m.GetSubstructMatches(Chem.MolFromSmarts("c-O-[CH3]"))}
    if any(a.GetAtomicNum() != 6 and a.GetIdx() != x and a.GetIdx() not in methoxy
           for a in m.GetAtoms()):
        return
    for atom in m.GetAtomWithIdx(ipso).GetNeighbors():
        if atom.GetIsAromatic() and atom.GetTotalNumHs() == 1:
            ortho = atom.GetIdx()
            for attack in (ipso, ortho):
                yield ipso, x, ortho, attack


def _extras(m, x):
    atom = m.GetAtomWithIdx(x)
    isotope = atom.GetIsotope() or ""
    return f"[{isotope}{atom.GetSymbol()}-]", "[NH2-]"


def _localize(state, ipso, ortho):
    """Use one Kekulé convention on both sides of the formal triple bond."""
    Chem.Kekulize(state, clearAromaticFlags=True)
    if state.GetBondBetweenAtoms(ipso, ortho).GetBondType() == Chem.BondType.SINGLE:
        for bond in state.GetBonds():
            if bond.IsInRing():
                bond.SetBondType(Chem.BondType.DOUBLE if bond.GetBondType() == Chem.BondType.SINGLE
                                  else Chem.BondType.SINGLE)


def _flow(m, site):
    ipso, x, ortho, attack = site
    other = ortho if attack == ipso else ipso
    base = m.GetNumAtoms()
    nucleophile = base + 1
    state = Chem.CombineMols(m, Chem.MolFromSmiles(_INPUTS))
    _localize(state, ipso, ortho)
    p = _Replay(state, [ortho, base])
    h = p.hydrogen(ortho)
    p.step("Formal elimination: amide removes ortho H and halide leaves to give benzyne",
           (base, (base, h), .35), ((ortho, h), (ortho, ipso), -.35), ((ipso, x), x, .35))
    _localize(p.state, ipso, ortho)
    p.step("Amide adds to benzyne; the extra pi pair goes to the opposite carbon",
           (nucleophile, (nucleophile, attack), .35), ((attack, other), other, -.35))
    _localize(p.state, ipso, ortho)
    p.proton("Ammonia protonates the aryl anion and regenerates amide", base, other)
    return p


def _predict(m, key, medium, temperature, notes):
    if (key not in _KEYS or medium not in {"", "nh3", "nh3(l)", "liquidnh3", "ammonia", "liquidammonia"}
            or temperature is not None and not -78 <= temperature <= -33):
        notes.append("This model assumes liquid ammonia near atmospheric pressure.")
        return []
    notes.append("Assume liquid ammonia, excess amide and neutral isolation. Two amides model base "
                 "and nucleophile; one is regenerated. Na+ omitted. Elimination is a net step, "
                 "not a timing claim. Neither ortho site nor attack end is ranked.")
    rows = []
    for site in _sites(m):
        ipso, x, ortho, attack = site
        extras = _extras(m, x)
        fragments = Chem.MolToSmiles(Chem.RemoveHs(_flow(m, site).state)).split(".")
        for extra in extras:
            fragments.remove(extra)
        product, = fragments
        changes = {"aryne": site, "net_inputs": _INPUTS, "coproducts": extras,
                   "broken_bonds": [(ipso, x)], "formed_bonds": [(attack, "NH2")]}
        row = _row(product, _KIND, _NAME,
                   f"Loss of H from C[{ortho}] gives benzyne C[{ipso}]–C[{ortho}]; "
                   f"amide attacks C[{attack}].",
                   "Aromatic substitution creates no tetrahedral center.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        rows.append(row)
    if not rows:
        notes.append("Requires a simple monohalobenzene with an ortho H; activated SNAr excluded.")
    return rows


def _endpoint(m, row, key):
    site = row.changes.get("aryne")
    if (key not in _KEYS or site not in list(_sites(m)) or row.template != _NAME
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}):
        return None, _KIND, "Incorrect benzyne generation or capture site."
    ipso, x, ortho, attack = site
    if (row.changes.get("net_inputs") != _INPUTS or row.changes.get("coproducts") != _extras(m, x)
            or row.changes.get("broken_bonds") != [(ipso, x)]
            or row.changes.get("formed_bonds") != [(attack, "NH2")]):
        return None, _KIND, "Incorrect benzyne bond edits or inventory."
    graph = Chem.RWMol(m)
    graph.RemoveBond(ipso, x)
    if attack == ortho:
        graph.GetAtomWithIdx(ortho).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(ipso).SetNumExplicitHs(1)
    graph.AddBond(attack, graph.AddAtom(Chem.Atom(7)), Chem.BondType.SINGLE)
    graph.RemoveAtom(x)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _KIND, "Checked ortho H, halide removal and amination at a benzyne terminus."


def _path(m, row, key):
    graph, kind, note = _endpoint(m, row, key)
    if graph is None:
        raise ValueError(note)
    if row.mechanism != kind or row.products != (Chem.MolToSmiles(graph),):
        raise ValueError("Incorrect benzyne mechanism or product.")
    path = _flow(m, row.changes["aryne"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Benzyne ledger mismatch.")
    return path.steps
