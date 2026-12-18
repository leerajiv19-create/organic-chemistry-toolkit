"""Single halogen addition and oxidative hydroboration of acyclic monoalkynes."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row


_HALOGENS = {"Cl2": "Cl", "Br2": "Br"}
_ANTI = "anti alkyne halogenation"
_OXIDATION = "alkyne hydroboration–oxidation"
_INERT = {"", "ch2cl2", "dcm", "dichloromethane", "ccl4", "carbontetrachloride"}


def _sites(m, key):
    multiple = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if (len(multiple) != 1 or multiple[0].GetBondType() != Chem.BondType.TRIPLE
            or m.GetRingInfo().NumRings() or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in m.GetAtoms())):
        return ()
    a, b = multiple[0].GetBeginAtomIdx(), multiple[0].GetEndAtomIdx()
    if key in _HALOGENS:
        return ((a, b),)
    if key == "BH3" and all(m.GetAtomWithIdx(i).GetDegree() == 2 for i in (a, b)):
        return ((a, b), (b, a))
    return ()


def _inventory(key):
    if key == "BH3":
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
        return None
    oxidation = key == "BH3"
    if medium not in ({"", "thf", "drythf"} if oxidation else _INERT):
        notes.append("Require THF before oxidative workup." if oxidation else
                     "Single halogen addition assumes a non-nucleophilic medium.")
        return []
    if oxidation:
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
        changes = dict(alkyne_path=key, net_inputs=inputs, coproducts=extras,
                       bond_order_changes=[(a, b, 3, 1 if oxidation else 2)])
        if oxidation:
            bond.SetBondType(Chem.BondType.SINGLE)
            graph.GetAtomWithIdx(b).SetNoImplicit(False)
            graph.AddBond(a, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
            Chem.SanitizeMol(graph)
            mechanism = _OXIDATION
            reason = f"OH at C[{a}] in the enol gives the ketone there. Consider both sites without ranking."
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
    mechanism = _OXIDATION if key == "BH3" else _ANTI
    pair = next(((a, b) for a, b in _sites(m, key)
                 if row.sites == {1: (0, a), 2: (0, b)}), None)
    if (pair is None or row.changes.get("alkyne_path") != key or row.template != mechanism
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _inventory(key)):
        return None, mechanism, "Inconsistent monoalkyne sites, reagent or inventory."
    if key == "BH3":
        rhs = "[C:1](=O)[CH2:2]"
        note = "The enol OH site becomes a ketone; the adjacent alkyne carbon becomes CH2."
    else:
        x = _HALOGENS[key]
        rhs = f"{x}/[C:1]=[C:2]/{x}"
        note = "One equivalent adds across the triple bond with the two halogens trans."
    reaction = rdChemReactions.ReactionFromSmarts("[C:1]#[C:2]>>" + rhs)
    for product, in reaction.RunReactants((m,)):
        if key == "BH3" and product.GetAtomWithIdx(0).GetIntProp("react_atom_idx") != pair[0]:
            continue
        Chem.SanitizeMol(product)
        return Chem.MolFromSmiles(Chem.MolToSmiles(product)), mechanism, note
    return None, mechanism, "Missing alkyne transformation."


def _oxidize(path, a, b, boron):
    oxygen, base, water = boron + 1, boron + 2, boron + 3
    h = path.hydrogen(boron)
    path.step("Syn B–H addition to the alkyne; reserve alkaline peroxide for workup",
              ((a, b), (a, boron), .35), ((boron, h), (h, b), -.35))
    # The two original carbon substituents remain cis through vinyl migration.
    bond = path.state.GetBondBetweenAtoms(a, b)
    left, right = (next(n.GetIdx() for n in atom.GetNeighbors()
                        if n.GetAtomicNum() == 6 and n.GetIdx() not in (a, b))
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
    from ._carbonyl_flow import _Replay

    expected, mechanism, note = _endpoint(row, m, key)
    if expected is None or row.mechanism != mechanism or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Invalid alkyne endpoint. " + note)
    a, b = (row.sites[i][1] for i in (1, 2))
    x = m.GetNumAtoms()
    state = Chem.CombineMols(m, Chem.MolFromSmiles(row.changes["net_inputs"]))
    if key == "BH3":
        path = _Replay(state, [x, x + 2, x + 3])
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
