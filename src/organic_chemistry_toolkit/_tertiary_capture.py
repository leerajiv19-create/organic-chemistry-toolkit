"""Direct alcohol solvolysis at a specified tertiary alkyl halide stereocenter."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_ALCOHOLS = {"MeOH": ("OC", "methanol", "ch3oh"), "EtOH": ("OCC", "ethanol", "ch3ch2oh")}
_CAPTURE = {"MeOH": "halide to methyl ether", "EtOH": "halide to ethyl ether"}
_LOSS = "dehydrohalogenation"


def _site(m):
    """Three straight alkyl arms, or a 1,2-dialkylcyclopentane with both centers defined."""
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    others = [a for a in m.GetAtoms() if a.GetAtomicNum() != 6]
    if len(others) != 1 or others[0].GetAtomicNum() not in (17, 35, 53) or others[0].GetDegree() != 1:
        return None
    halide = others[0]
    center, = halide.GetNeighbors()
    if center.GetDegree() != 4:
        return None
    c = center.GetIdx()
    branches = [a for a in m.GetAtoms() if a.GetIdx() != c and a.GetDegree() > 2]
    rings = m.GetRingInfo().AtomRings()
    required = {c}
    if rings:
        if (len(rings) != 1 or len(rings[0]) != 5 or c not in rings[0] or len(branches) != 1
                or branches[0].GetDegree() != 3 or branches[0].GetIdx() not in rings[0]
                or not m.GetBondBetweenAtoms(c, branches[0].GetIdx())):
            return None
        required.add(branches[0].GetIdx())
    elif branches:
        return None
    if {s.centeredOn for s in Chem.FindPotentialStereo(m)
            if s.specified == Chem.StereoSpecified.Specified} != required:
        return None
    return c, halide.GetIdx()


def _inventory(m, x, key, capture):
    alcohol = _ALCOHOLS[key][0]
    protonated = Chem.CanonSmiles("[OH2+]" + alcohol[1:])
    return ".".join([alcohol] * (2 if capture else 1)), [
        f"[{m.GetAtomWithIdx(x).GetSymbol()}-]", protonated]


def _geometries(m, c, beta):
    if m.GetBondBetweenAtoms(c, beta).IsInRing() or m.GetAtomWithIdx(beta).GetDegree() == 1:
        return ("fixed",)
    return ("cis", "trans")


def _geometry(graph, source, c, beta, mode, indices=None):
    """Cis/trans refers to the selected carbon neighbors, not a CIP E/Z label."""
    if mode == "fixed":
        return

    def ref(i, other):
        return next(a.GetIdx() for a in source.GetAtomWithIdx(i).GetNeighbors()
                    if a.GetAtomicNum() == 6 and a.GetIdx() != other)

    left, right = ref(c, beta), ref(beta, c)
    if indices is not None:
        c, beta, left, right = (indices[i] for i in (c, beta, left, right))
    bond = graph.GetBondBetweenAtoms(c, beta)
    bond.SetStereoAtoms(*((left, right) if bond.GetBeginAtomIdx() == c else (right, left)))
    bond.SetStereo(Chem.BondStereo.STEREOCIS if mode == "cis" else Chem.BondStereo.STEREOTRANS)
    Chem.SetDoubleBondNeighborDirections(graph)


def _predict(m, key, medium, temperature, notes):
    if key not in _ALCOHOLS or medium not in ("", key.lower(), *_ALCOHOLS[key][1:]):
        return None
    site = _site(m)
    if site is None:
        return None
    c, x = site
    notes.append(f"Assume {key} as solvent. Compare direct SN1 and E1 after ionization; "
                 "no rearrangement, face preference or product ratio is inferred.")
    if temperature is not None and temperature >= 60:
        notes.append("Heating can increase elimination; the relative amounts remain uncertain.")
    rows = []
    inputs, extras = _inventory(m, x, key, True)
    for face in ("retention", "inversion"):
        # Replace in place so the existing neighbor order describes spatial retention.
        ether = Chem.RWMol(m)
        ether.ReplaceAtom(x, Chem.Atom(8))
        tail = x
        for _ in _ALCOHOLS[key][0][1:]:
            idx = ether.AddAtom(Chem.Atom(6))
            ether.AddBond(tail, idx, Chem.BondType.SINGLE)
            tail = idx
        if face == "inversion":
            ether.GetAtomWithIdx(c).InvertChirality()
        Chem.SanitizeMol(ether)
        pair = "diastereomers" if m.GetRingInfo().NumRings() else "enantiomers"
        row = _row(Chem.MolToSmiles(ether), "SN1", _CAPTURE[key],
                   f"{key} traps the planar cation at C[{c}]; another solvent molecule removes H+.",
                   f"Spatial {face} at C[{c}]. Attack from opposite faces gives {pair}; "
                   "other centers stay fixed.",
                   {"tertiary_capture": face, "net_inputs": inputs, "coproducts": list(extras),
                    "broken_bonds": [(c, x)], "formed_bonds": [(c, "O")]})
        row["sites"] = {1: (0, c), 2: (0, x)}
        rows.append(row)

    inputs, extras = _inventory(m, x, key, False)
    for atom in m.GetAtomWithIdx(c).GetNeighbors():
        beta = atom.GetIdx()
        if beta == x:
            continue
        for mode in _geometries(m, c, beta):
            alkene = Chem.RWMol(m)
            alkene.GetBondBetweenAtoms(c, beta).SetBondType(Chem.BondType.DOUBLE)
            for i in (c, beta):
                a = alkene.GetAtomWithIdx(i)
                a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                a.SetNumExplicitHs(0)
                a.SetNoImplicit(False)
            alkene.RemoveAtom(x)
            Chem.SanitizeMol(alkene)
            _geometry(alkene, m, c, beta, mode, {i: i - (i > x) for i in range(m.GetNumAtoms())})
            row = _row(Chem.MolToSmiles(alkene), "E1", _LOSS,
                       f"{key} can instead remove a beta H at C[{beta}], forming C[{c}]=C[{beta}].",
                       "Only the two alkene carbons lose tetrahedral configuration. No geometry ranked.",
                       {"tertiary_capture": mode, "net_inputs": inputs, "coproducts": list(extras),
                        "broken_bonds": [(c, x)], "bond_order_changes": [(c, beta, 1, 2)]})
            row["sites"] = {1: (0, c), 2: (0, x), 3: (0, beta)}
            rows.append(row)
    return rows


def _endpoint(row, m, key):
    """Rebuild from mapped reactions, independently of predicted product strings."""
    mode = row.changes.get("tertiary_capture")
    capture = mode in ("retention", "inversion")
    mechanism = "SN1" if capture else "E1"
    invalid = None, mechanism, "Inconsistent tertiary site, face, solvent or inventory."
    site = _site(m)
    if site is None or key not in _ALCOHOLS:
        return invalid
    c, x = site
    sites = {1: (0, c), 2: (0, x)}
    if (row.template != (_CAPTURE[key] if capture else _LOSS)
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _inventory(m, x, key, capture)):
        return invalid
    if capture:
        tag = "@" if mode == "retention" else "@@"
        pattern = f"[C@:1]-[Cl,Br,I:2]>>[C{tag}:1]-{_ALCOHOLS[key][0]}.[*-:2]"
        note = "Only the halide-bearing center can change spatial configuration in direct capture."
    else:
        beta = next((a.GetIdx() for a in m.GetAtomWithIdx(c).GetNeighbors()
                     if a.GetIdx() != x and row.sites.get(3) == (0, a.GetIdx())), None)
        if beta is None or mode not in _geometries(m, c, beta):
            return invalid
        sites[3] = (0, beta)
        h = m.GetAtomWithIdx(beta).GetTotalNumHs()
        pattern = f"[C:1](-[Cl,Br,I:2])-[CH{h}:3]>>[C:1]=[CH{h-1}:3].[*-:2]"
        note = "Direct beta loss preserves the carbon skeleton and all remote stereocenters."
    if row.sites != sites:
        return invalid
    for product, _ in rdChemReactions.ReactionFromSmarts(pattern).RunReactants((m,)):
        if not capture and product.GetAtomWithIdx(1).GetIntProp("react_atom_idx") != beta:
            continue
        Chem.SanitizeMol(product)
        if not capture:
            indices = {a.GetIntProp("react_atom_idx"): a.GetIdx() for a in product.GetAtoms()}
            _geometry(product, m, c, beta, mode, indices)
        return Chem.MolFromSmiles(Chem.MolToSmiles(product)), mechanism, note
    return invalid


def _path(m, key, row):
    from ._carbonyl_flow import _Replay

    expected, mechanism, note = _endpoint(row, m, key)
    if expected is None or mechanism != row.mechanism or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Invalid tertiary solvolysis endpoint. " + note)
    c, x = (row.sites[i][1] for i in (1, 2))
    mode = row.changes["tertiary_capture"]
    oxygen = m.GetNumAtoms()
    state = Chem.CombineMols(m, Chem.MolFromSmiles(row.changes["net_inputs"]))
    donor = oxygen if mechanism == "SN1" else row.sites[3][1]
    path = _Replay(state, [donor])
    path.step("Halide takes the bonding pair, leaving a planar tertiary cation", ((c, x), x, .35))
    path.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if mechanism == "SN1":
        path.step(f"{key} attacks one face of the cation ({mode})", (oxygen, (oxygen, c), .35))
        center = path.state.GetAtomWithIdx(c)
        original = m.GetAtomWithIdx(c)
        center.SetChiralTag(original.GetChiralTag())
        # Incoming oxygen is appended last, unlike the outgoing halide.
        order = [a.GetIdx() for a in original.GetNeighbors()]
        if bool((3 - order.index(x)) % 2) != (mode == "inversion"):
            center.InvertChirality()
        path.proton("A second solvent molecule deprotonates the oxonium ion",
                    oxygen, oxygen + len(_ALCOHOLS[key][0]))
    else:
        h = path.hydrogen(donor)
        path.step("Solvent removes a beta proton; the C–H pair forms the double bond",
                  (oxygen, (oxygen, h), .35), ((donor, h), (donor, c), -.35))
        path.state.GetAtomWithIdx(donor).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        _geometry(path.state, m, c, donor, mode)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Tertiary solvolysis did not recover the full inventory.")
    return path.steps
