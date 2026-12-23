"""Single HX or halogen addition and oxidative hydroboration of monoalkynes."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_HALOGENS = {"Cl2": "Cl", "Br2": "Br"}
_ANTI = "anti alkyne halogenation"
_OXIDATION = "alkyne hydroboration–oxidation"
_TERMINAL = "BH3 then alkaline peroxide (terminal alkyne)"
_BORANES = {"BH3", _TERMINAL}
_INERT = {"", "ch2cl2", "dcm", "dichloromethane", "ccl4", "carbontetrachloride"}


def _sites(m, key):
    multiple = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if (len(multiple) != 1 or multiple[0].GetBondType() != Chem.BondType.TRIPLE
            or (m.GetRingInfo().NumRings() and key != _TERMINAL) or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in m.GetAtoms())):
        return ()
    a, b = multiple[0].GetBeginAtomIdx(), multiple[0].GetEndAtomIdx()
    if key == _TERMINAL and sorted(m.GetAtomWithIdx(i).GetDegree() for i in (a, b)) == [1, 2]:
        return ((a, b), (b, a))
    if key in _HALOGENS or key == "HBr":
        return ((a, b),)
    if key == "BH3" and all(m.GetAtomWithIdx(i).GetDegree() == 2 for i in (a, b)):
        return ((a, b), (b, a))
    return ()


def _hbr_geometry(smiles):
    """Read actual CIP geometry, not the traversal-dependent slash directions."""
    mol = Chem.MolFromSmiles(smiles)
    bond, = [b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
    return {Chem.BondStereo.STEREOZ: "Z", Chem.BondStereo.STEREOE: "E"}.get(bond.GetStereo(), "")


def _hbr_endpoint(row, m, key):
    """Reconstruct the stated attack site and H/Br relationship from carbon origins."""
    invalid = None, "alkyne addition", "Check the monoalkyne, protonation site and geometry."
    if (key != "HBr" or not _sites(m, key)
            or row.template not in {"internal alkyne hydrobromination", "terminal alkyne hydrobromination"}
            or row.changes.get("net_inputs") != "Br" or row.changes.get("coproducts") != ()):
        return invalid
    internal = row.template == "internal alkyne hydrobromination"
    query = "[C](#[C][#6])[#6]" if internal else "[C](#[CH;D1])[#6]"
    match = next((hit for hit in m.GetSubstructMatches(Chem.MolFromSmarts(query), uniquify=False)
                  if row.sites == {i: (0, atom) for i, atom in enumerate(hit, 1)}), None)
    geometry = row.changes["vinyl_bromide"]
    if not match or geometry not in ({"", "E", "Z"} if internal else {""}):
        return invalid
    a, b = match[:2]
    graph = Chem.RWMol(m)
    bond = graph.GetBondBetweenAtoms(a, b)
    bond.SetBondType(Chem.BondType.DOUBLE)
    graph.GetAtomWithIdx(b).SetNumExplicitHs(1 if internal else 2)
    graph.GetAtomWithIdx(b).SetNoImplicit(True)
    graph.AddBond(a, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    if geometry:
        # H and Br trans means the two carbon chains are also trans.
        refs = (match[3], match[2])
        bond.SetStereoAtoms(*(refs if bond.GetBeginAtomIdx() == a else refs[::-1]))
        bond.SetStereo(Chem.BondStereo.STEREOTRANS if geometry == "Z" else Chem.BondStereo.STEREOCIS)
        Chem.SetDoubleBondNeighborDirections(graph)
    return Chem.MolFromSmiles(Chem.MolToSmiles(graph)), "alkyne addition", "Checked vinyl bromide site and geometry."


def _hbr_path(m, row):
    """Formal ionic bookkeeping, without assuming a long-lived free vinyl cation."""
    expected, mechanism, note = _hbr_endpoint(row, m, "HBr")
    if expected is None or row.mechanism != mechanism or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Invalid vinyl bromide endpoint. " + note)
    a, b = row.sites[1][1], row.sites[2][1]
    br = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("Br")), [br])
    h = p.hydrogen(br)
    p.step("Protonate one alkyne carbon; draw a formal vinyl cation and bromide",
           ((a, b), (b, h), .35), ((br, h), br, -.35))
    p.step("Bromide captures the electron-deficient vinyl carbon", (br, (br, a), .35))
    geometry = row.changes["vinyl_bromide"]
    if geometry:
        bond = p.state.GetBondBetweenAtoms(a, b)
        refs = (br, row.sites[3][1])
        bond.SetStereoAtoms(*(refs if bond.GetBeginAtomIdx() == a else refs[::-1]))
        bond.SetStereo(Chem.BondStereo.STEREOCIS if geometry == "Z" else Chem.BondStereo.STEREOTRANS)
        Chem.SetDoubleBondNeighborDirections(p.state)
    if not p.matches(row.products[0], []):
        raise ValueError("Vinyl bromide site or geometry differs from the selected product.")
    return p.steps


def _inventory(key):
    if key in _BORANES:
        # One B–H transfer only. Stop bookkeeping at H2BOH, not a claim about
        # the ultimate speciation of boron in excess alkaline peroxide.
        return "B.[O-]O.O", ["BO", "[OH-]"]
    return _HALOGENS[key] * 2, []


def _anti(m, a, b, x, y):
    bond = m.GetBondBetweenAtoms(a, b)
    bond.SetStereoAtoms(x, y)
    bond.SetStereo(Chem.BondStereo.STEREOE)
    Chem.SetDoubleBondNeighborDirections(m)


def _predict(m, key, medium, notes):
    sites = _sites(m, key)
    if not sites:
        if key == _TERMINAL:
            notes.append("Requires one substituted terminal alkyne without competing unsaturation.")
            return []
        return None
    oxidation = key in _BORANES
    if medium not in ({"", "thf", "drythf"} if oxidation else _INERT):
        notes.append("Require THF before oxidative workup." if oxidation else
                     "Single halogen addition assumes a non-nucleophilic medium.")
        return []
    if oxidation:
        if key == _TERMINAL:
            notes.append("Single-addition limit only. Terminal attack is less crowded, but BH3 can add "
                         "again. Do not infer selective aldehyde formation as with a bulky dialkylborane.")
        notes.append("Assume BH3 in THF, then aqueous alkaline H2O2. Replay tracks one B–H "
                     "transfer with HOO−; H2BOH is a formal residue, not final boron speciation.")
    else:
        notes.append(f"Assume one equivalent of {key} in an inert medium. Model anti addition "
                     "through a formal halonium bridge; excess halogen can add again.")
    rows = {}
    for a, b in sites:
        graph = Chem.RWMol(m)
        bond = graph.GetBondBetweenAtoms(a, b)
        inputs, extras = _inventory(key)
        changes = {"alkyne_path": key, "net_inputs": inputs, "coproducts": extras,
                   "bond_order_changes": [(a, b, 3, 1 if oxidation else 2)]}
        if oxidation:
            bond.SetBondType(Chem.BondType.SINGLE)
            for i in (a, b):
                graph.GetAtomWithIdx(i).SetNumExplicitHs(0)
                graph.GetAtomWithIdx(i).SetNoImplicit(False)
            graph.AddBond(a, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
            Chem.SanitizeMol(graph)
            mechanism = _OXIDATION
            carbonyl = "aldehyde" if m.GetAtomWithIdx(a).GetDegree() == 1 else "ketone"
            reason = f"OH at C[{a}] in the enol gives the {carbonyl} there. Consider both sites without ranking."
            stereo = "Syn addition, then oxidation with retention. Tautomerization erases enol geometry."
            changes["formed_bonds"] = [(a, "O"), (b, "H"), (b, "H")]
        else:
            symbol = _HALOGENS[key]
            bond.SetBondType(Chem.BondType.DOUBLE)
            for i in (a, b):
                graph.AddBond(i, graph.AddAtom(Chem.Atom(symbol)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            _anti(graph, a, b, m.GetNumAtoms(), m.GetNumAtoms() + 1)
            mechanism = _ANTI
            reason = f"One {symbol} on each alkyne carbon; stop at the dihaloalkene."
            stereo = "Opposite halogens give E geometry."
            changes["formed_bonds"] = [(a, symbol), (b, symbol)]
        smiles = Chem.MolToSmiles(graph)
        row = _row(smiles, mechanism, mechanism, reason, stereo, changes)
        row["sites"] = {1: (0, a), 2: (0, b)}
        rows.setdefault(smiles, row)
    return list(rows.values())


def _endpoint(row, m, key):
    """Cross-check the net transformation with a mapped reaction, independent of graph edits."""
    mechanism = _OXIDATION if key in _BORANES else _ANTI
    pair = next(((a, b) for a, b in _sites(m, key)
                 if row.sites == {1: (0, a), 2: (0, b)}), None)
    if (pair is None or row.changes.get("alkyne_path") != key or row.template != mechanism
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _inventory(key)):
        return None, mechanism, "Inconsistent monoalkyne sites, reagent or inventory."
    if key in _BORANES:
        a, b = pair
        rhs = ("[CH:1]" if m.GetAtomWithIdx(a).GetTotalNumHs() else "[C:1]") + "(=O)"
        rhs += "[CH3:2]" if m.GetAtomWithIdx(b).GetTotalNumHs() else "[CH2:2]"
        note = "The enol OH site becomes a carbonyl; the adjacent alkyne carbon gains two H."
    else:
        x = _HALOGENS[key]
        rhs = f"{x}/[C:1]=[C:2]/{x}"
        note = "One equivalent adds across the triple bond with the two halogens trans."
    reaction = rdChemReactions.ReactionFromSmarts("[C:1]#[C:2]>>" + rhs)
    for product, in reaction.RunReactants((m,)):
        if key in _BORANES and product.GetAtomWithIdx(0).GetIntProp("react_atom_idx") != pair[0]:
            continue
        Chem.SanitizeMol(product)
        return Chem.MolFromSmiles(Chem.MolToSmiles(product)), mechanism, note
    return None, mechanism, "Missing alkyne transformation."


def _oxidize(path, a, b, boron):
    oxygen, base, water = boron + 1, boron + 2, boron + 3
    h = path.hydrogen(boron)
    path.step("Syn B–H addition to the alkyne; reserve alkaline peroxide for workup",
              ((a, b), (a, boron), .35), ((boron, h), (h, b), -.35))
    # Carbon substituents remain cis; for a terminal alkyne use the original H.
    bond = path.state.GetBondBetweenAtoms(a, b)
    # When H adds to a terminal carbon, CH2 has no alkene geometry.
    # Different ledger map numbers do not make its two hydrogens distinct.
    if any(n.GetAtomicNum() == 6 and n.GetIdx() != a for n in path.state.GetAtomWithIdx(b).GetNeighbors()):
        left, right = (next(n.GetIdx() for n in atom.GetNeighbors()
                            if n.GetIdx() not in (a, b, boron, h))
                       for atom in (bond.GetBeginAtom(), bond.GetEndAtom()))
        bond.SetStereoAtoms(left, right)
        bond.SetStereo(Chem.BondStereo.STEREOCIS)
        Chem.SetDoubleBondNeighborDirections(path.state)
    path.step("Workup: hydroperoxide anion attacks the vinylborane",
              (oxygen, (oxygen, boron), .35))
    path.step("Vinyl migration to oxygen with retention; peroxide cleavage releases hydroxide",
              ((boron, a), (a, oxygen), .35), ((oxygen, base), base, -.35))
    h = path.hydrogen(water)
    path.step("Net hydrolysis releases the enol and a formal H2BOH residue",
              (water, (water, boron), .35), ((boron, oxygen), oxygen, -.35),
              (oxygen, (oxygen, h), .35), ((water, h), water, -.35))
    path.proton("Hydroxide deprotonates the enol to give an enolate", oxygen, base)
    h = path.hydrogen(base)
    path.step("Tautomerization: protonate carbon from water as C=O forms; regenerate hydroxide",
              (oxygen, (oxygen, a), .35), ((a, b), (b, h), -.35), ((base, h), base, .35))
    path.state.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)
    for bond in path.state.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)


def _path(m, key, row):
    expected, mechanism, note = _endpoint(row, m, key)
    if expected is None or row.mechanism != mechanism or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Invalid alkyne endpoint. " + note)
    a, b = (row.sites[i][1] for i in (1, 2))
    x = m.GetNumAtoms()
    state = Chem.CombineMols(m, Chem.MolFromSmiles(row.changes["net_inputs"]))
    if key in _BORANES:
        path = _Replay(state, [a, b, x, x + 2, x + 3])
        _oxidize(path, a, b, x)
    else:
        y = x + 1
        path = _Replay(state, None)
        path.step("Formal bridged halonium model: use one alkyne pi pair and release halide",
                  ((a, b), (a, x), .35), ((x, y), y, -.35), (x, (x, b), .35))
        path.step("Halide opens the bridge from the opposite face to give the E dihaloalkene",
                  (y, (y, b), .35), ((b, x), x, -.35))
        _anti(path.state, a, b, x, y)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Alkyne replay did not recover the full product and coproduct inventory.")
    return path.steps
