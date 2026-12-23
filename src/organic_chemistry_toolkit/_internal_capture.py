"""Tethered capture of a primary halide or protonated terminal epoxide."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_AMINE = "n-BuLi (amino halide)"
_ETHER = "H+ (epoxy alcohol)"
_KEYS = {_AMINE, _ETHER}
_NAMES = {_AMINE: "intramolecular amide displacement", _ETHER: "intramolecular epoxide opening"}
_NH = Chem.MolFromSmarts("[NH2;+0]-[CX4]")
_OH = Chem.MolFromSmarts("[OH;+0]-[CX4]")
_HALIDE = Chem.MolFromSmarts("[CH2;!R]-[Cl,Br]")
_EPOXIDE = Chem.MolFromSmarts("[CH;R1]1[O;R1][CH2;R1]1")


def _register(add):
    add(_AMINE, "intramolecular substitution",
        "Deprotonate the amine, then close by backside attack at a primary halide.",
        "Dry ether or THF; one equivalent of n-butyllithium. Halogen–metal exchange can compete.",
        "NCCCCCl", _NAMES[_AMINE])
    add(_ETHER, "intramolecular substitution",
        "A tethered alcohol opens the protonated epoxide, then loses a proton.",
        "Terminal epoxide and one alcohol. Assume low water activity; external capture can compete.",
        "OCCCC1CO1", _NAMES[_ETHER])


def _sites(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum() or a.GetIsotope()
                   for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return
    other = sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
    if key == _AMINE:
        if other not in ([7, 17], [7, 35]) or not m.HasSubstructMatch(_NH) or not m.HasSubstructMatch(_HALIDE):
            return
        donor = m.GetSubstructMatch(_NH)[0]
        a, x = m.GetSubstructMatch(_HALIDE)
        if any(n.GetDegree() == 4 for n in m.GetAtomWithIdx(a).GetNeighbors()):
            return
        targets = (a,)
    else:
        if other != [8, 8] or not m.HasSubstructMatch(_OH) or not m.HasSubstructMatch(_EPOXIDE):
            return
        donor = m.GetSubstructMatch(_OH)[0]
        inner, x, outer = m.GetSubstructMatch(_EPOXIDE)
        targets = (inner, outer)
    for a in targets:
        chain = Chem.GetShortestPath(m, donor, a)
        if (len(chain) in (5, 6) and x not in chain
                and sum(m.GetAtomWithIdx(i).IsInRing() for i in chain if i not in targets) <= 1):
            yield donor, a, x, len(chain)


def _inventory(m, key, site):
    if key == _AMINE:
        return "CCCC[Li]", ("CCCC", "[Li+]", f"[{m.GetAtomWithIdx(site[2]).GetSymbol()}-]")
    return "[OH3+]", ("[OH3+]",)


def _flow(m, key, site):
    donor, a, x, _ = site
    offset = m.GetNumAtoms()
    reagent, _ = _inventory(m, key, site)
    amine = key == _AMINE
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(reagent)), [donor] if amine else [donor, offset])
    if amine:
        h = p.hydrogen(donor)
        p.step("Butyllithium removes N–H, forming butane and a lithium amide",
               ((offset + 3, offset + 4), (offset + 3, h), .35), ((donor, h), donor, -.35))
    else:
        p.proton("Activate the epoxide by protonating oxygen", offset, x)
    p.step("Intramolecular backside attack closes the ring", (donor, (donor, a), .35), ((a, x), x, -.35))
    order = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()]
    if (len(order) - 1 - order.index(x)) % 2 == 0:
        p.state.GetAtomWithIdx(a).InvertChirality()
    if not amine:
        p.proton("Deprotonate the cyclic oxonium ion and regenerate the acid", donor, offset)
    return p


def _predict(m, key, medium, temperature, notes):
    amine = key == _AMINE
    if amine:
        if medium not in {"", "ether", "dryether", "thf", "drythf"} or temperature is not None and temperature > 25:
            return []
        notes.append("Assume rapid N–H deprotonation in dry solvent. Exchange with halogen and "
                     "intermolecular alkylation may compete. Butane is in the reagent balance.")
    else:
        if medium not in {"", "dcm", "ch2cl2", "toluene"}:
            return []
        notes.append("Hydronium represents catalytic proton transfer, not bulk water. "
                     "Only five- and six-membered closures are compared; dehydration can compete.")
    rows = []
    for site in _sites(m, key):
        donor, a, x, size = site
        path = _flow(m, key, site)
        inputs, extras = _inventory(m, key, site)
        fragments = Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".")
        for fragment in extras:
            fragments.remove(fragment)
        product, = fragments
        changes = {"internal_capture": site, "net_inputs": inputs, "coproducts": extras,
                   "formed_bonds": [(donor, a)], "broken_bonds": [(a, x)]}
        row = _row(product, "intramolecular substitution", _NAMES[key],
                   f"Atom [{donor}] attacks C[{a}] to form a {size}-membered ring.",
                   "Backside opening inverts the attacked center. Unspecified configurations stay unspecified.",
                   changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site[:3], 1)}
        if not amine and size == 5 and m.GetAtomWithIdx(a).GetTotalNumHs() == 1:
            row["within"] = 1
            notes.append("Five-membered exo opening attacks the more substituted epoxide carbon. "
                         "Both the approach geometry and acid polarization support this site.")
        rows.append(row)
    return rows


def _endpoint(m, row, key):
    site = row.changes.get("internal_capture")
    kind = "intramolecular substitution"
    if (site not in list(_sites(m, key)) or row.template != _NAMES[key]
            or row.sites != {i: (0, j) for i, j in enumerate(site[:3], 1)}
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _inventory(m, key, site)):
        return None, kind, "Incorrect ring closure site or inventory."
    donor, a, x, _ = site
    if (row.changes.get("formed_bonds") != [(donor, a)]
            or row.changes.get("broken_bonds") != [(a, x)]):
        return None, kind, "Incorrect ring closure bond edits."
    graph = Chem.RWMol(m)
    graph.RemoveBond(a, x)
    graph.AddBond(donor, a, Chem.BondType.SINGLE)
    atom = graph.GetAtomWithIdx(donor)
    atom.SetNumExplicitHs(m.GetAtomWithIdx(donor).GetTotalNumHs() - 1)
    initial = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()]
    final = [x if n.GetIdx() == donor else n.GetIdx() for n in graph.GetAtomWithIdx(a).GetNeighbors()]
    parity = sum(initial.index(i) > initial.index(j) for k, i in enumerate(final) for j in final[k+1:])
    if not parity % 2:
        graph.GetAtomWithIdx(a).InvertChirality()
    if key == _AMINE:
        graph.RemoveAtom(x)
    else:
        graph.GetAtomWithIdx(x).SetNumExplicitHs(1)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, kind, "Checked the new ring bond, leaving bond and local inversion."


def _path(m, row, key):
    expected, kind, note = _endpoint(m, row, key)
    if expected is None or row.mechanism != kind or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError(note)
    path = _flow(m, key, row.changes["internal_capture"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Ring closure ledger mismatch.")
    return path.steps
