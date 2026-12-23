"""Net neutral Heck coupling with electron-poor terminal alkenes."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_KEY = "Pd(0), Et3N (Heck)"
_NAME = "Heck coupling"
_HALIDE = Chem.MolFromSmarts("[c,$([CH;!R]=[CH,CH2])]-[Br,I]")
_ACCEPTOR = Chem.MolFromSmarts("[CH2]=[CH]-[$(C#N),$(C(=O)O[CH3]),$(C(=O)O[CH2][CH3])]")
_LINEAR = rdChemReactions.ReactionFromSmarts(
    "[C,c:1][Br,I].[CH2:2]=[CH:3][#6:4]>>[*:1]-[CH:2]=[CH:3]-[#6:4]")
_BRANCHED = rdChemReactions.ReactionFromSmarts(
    "[C,c:1][Br,I].[CH2:2]=[CH:3][#6:4]>>[*:1]-[C:3](=[CH2:2])-[#6:4]")


def _register(add, partners):
    add(_KEY + "|Heck reaction|Mizoroki-Heck", _NAME,
        "Oxidative addition, alkene insertion and syn beta-hydride elimination. "
        "The base captures HX as Pd(0) is regenerated.",
        "Net model for simple aryl or vinyl bromides and iodides with acrylates or acrylonitrile.",
        "C/C=C/Br", _NAME)
    partners[_KEY] = "C=CC(=O)OC"


def _site(m, p):
    if any(len(Chem.GetMolFrags(x)) != 1 or x.GetStereoGroups()
           or any(a.GetIsotope() or a.GetFormalCharge() or a.GetAtomMapNum()
                  or a.GetNumRadicalElectrons() for a in x.GetAtoms()) for x in (m, p)):
        return None
    halide, alkene = m.GetSubstructMatch(_HALIDE), p.GetSubstructMatch(_ACCEPTOR)
    if (not halide or not alkene
            or sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6) not in ([35], [53])):
        return None
    aryl = m.GetAtomWithIdx(halide[0]).GetIsAromatic()
    if (sum(b.GetBondType() == Chem.BondType.DOUBLE for b in m.GetBonds()) != int(not aryl)
            or m.GetRingInfo().NumRings() != int(aryl)
            or any(b.GetBondType() == Chem.BondType.TRIPLE for b in m.GetBonds())):
        return None
    return halide + alkene


def _set_geometry(graph, a, b, left, right, stereo):
    bond = graph.GetBondBetweenAtoms(a, b)
    bond.SetStereoAtoms(*((left, right) if bond.GetBeginAtomIdx() == a else (right, left)))
    bond.SetStereo(stereo)


def _predict(m, p, medium, temperature, notes):
    site = _site(m, p)
    if not site or medium not in {"", "dmf", "dmac", "toluene", "acetonitrile", "mecn"}:
        notes.append("Require an uncomplicated aryl or vinyl Br/I and acrylonitrile or methyl/ethyl acrylate.")
        return []
    c, x, a, b, group = site
    offset = m.GetNumAtoms()
    crowded = any(n.GetDegree() > 2 for n in m.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != x)
    rank = not crowded and (temperature is None or 20 <= temperature <= 140) and not any(
        s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(m))
    notes.append("Assume conventional neutral Heck conditions. The electron-poor alkene favors "
                 "linear insertion; rotation before syn elimination usually favors the less crowded "
                 "E product. HX is a formal balance term captured by base. No Pd arrow replay.")
    rows = []
    for mode in ("E", "Z", "branched"):
        linear = mode != "branched"
        target = a if linear else b
        graph = Chem.RWMol(Chem.CombineMols(m, p))
        atom = graph.GetAtomWithIdx(offset + target)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        graph.AddBond(c, offset + target, Chem.BondType.SINGLE)
        # Replace the halogen reference on the original vinyl bond, even
        # when it was the first atom in the input drawing.
        vinyl = next((bond for bond in m.GetBonds() if x in bond.GetStereoAtoms()), None)
        graph.RemoveAtom(x)
        def shift(i):
            return i - int(i > x)
        if vinyl is not None:
            i, j = vinyl.GetBeginAtomIdx(), vinyl.GetEndAtomIdx()
            left, right = (offset + target if r == x else r for r in vinyl.GetStereoAtoms())
            _set_geometry(graph, shift(i), shift(j), shift(left), shift(right), vinyl.GetStereo())
        if linear:
            _set_geometry(graph, offset+a-1, offset+b-1, shift(c), offset+group-1,
                          Chem.BondStereo.STEREOE if mode == "E" else Chem.BondStereo.STEREOZ)
        Chem.SanitizeMol(graph)
        Chem.SetDoubleBondNeighborDirections(graph)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        changes = {"heck": mode, "net_inputs": "", "coproducts": (m.GetAtomWithIdx(x).GetSymbol(),),
                   "broken_bonds": [(c, x)], "formed_bonds": [((0, c), (1, target))]}
        row = _row(Chem.MolToSmiles(graph), _NAME, _NAME,
                   f"Couple C[{c}] to partner C[{target}] by {'linear' if linear else 'branched'} insertion.",
                   f"Retain specified vinyl geometry. New alkene: {mode}.", changes)
        row.update(sites={i: (int(i > 2), j) for i, j in enumerate(site, 1)},
                   within=int(rank and mode == "E"))
        rows.append(row)
    return rows


def _endpoint(m, p, row):
    invalid = None, _NAME, "Inconsistent Heck transfer site or geometry."
    site = _site(m, p)
    mode = row.changes.get("heck")
    if (not site or mode not in ("E", "Z", "branched") or row.template != _NAME
            or row.sites != {i: (int(i > 2), j) for i, j in enumerate(site, 1)}):
        return invalid
    c, x, a, b, _ = site
    linear = mode != "branched"
    if (row.changes.get("net_inputs") != ""
            or row.changes.get("formed_bonds") != [((0, c), (1, a if linear else b))]
            or row.changes.get("broken_bonds") != [(c, x)]
            or row.changes.get("coproducts") != (m.GetAtomWithIdx(x).GetSymbol(),)):
        return invalid
    (graph,), = (_LINEAR if linear else _BRANCHED).RunReactants((m, p))
    Chem.SanitizeMol(graph)
    if linear:
        _set_geometry(graph, 1, 2, 0, 3, Chem.BondStereo.STEREOE if mode == "E" else Chem.BondStereo.STEREOZ)
    for bond in m.GetBonds():
        if x in bond.GetStereoAtoms():
            origins = {atom.GetIntProp("react_atom_idx"): atom.GetIdx() for atom in graph.GetAtoms()
                       if atom.GetIntProp("react_idx") == 0}
            origins[x] = 1
            _set_geometry(graph, origins[bond.GetBeginAtomIdx()], origins[bond.GetEndAtomIdx()],
                          *(origins[r] for r in bond.GetStereoAtoms()), bond.GetStereo())
    Chem.SetDoubleBondNeighborDirections(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAME, "Checked C–X substitution, insertion orientation and alkene geometry."
