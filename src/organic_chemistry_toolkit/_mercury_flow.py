"""Formal aqueous Hg(II) hydration of monoalkynes.

Use HgOAc+ / acetate for straight chains or Hg2+ with sulfate counterions
for the acidic sulfate profile, not a speciation assignment. Combine
pi activation and water capture without assigning a free vinyl cation, bridge
geometry or enol E/Z. Assume protonolysis and an aqueous acid shuttle; omit
ligand exchange and solvent relays. Internal orientations are not ranked.
"""

from rdkit import Chem

from ._carbonyl_flow import _Replay


_TERMINAL = "terminal alkyne hydration"
_INTERNAL = "internal alkyne hydration"
_HYDRATION = "alkyne hydration"


def _sulfate_scope(m):
    rings = m.GetRingInfo()
    if (len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   or rings.NumAtomRings(a.GetIdx()) > 1 for a in m.GetAtoms())
            or any(len(r) not in {5, 6, 7} for r in rings.AtomRings())):
        return None
    multiple = [b for b in m.GetBonds() if not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE]
    if (len(multiple) != 1 or multiple[0].GetBondType() != Chem.BondType.TRIPLE
            or multiple[0].IsInRing()):
        return None
    ends = multiple[0].GetBeginAtom(), multiple[0].GetEndAtom()
    if any(n.GetIsAromatic() for end in ends for n in end.GetNeighbors()):
        return None  # Direct aryl conjugation can influence hydration orientation.
    return {0: _INTERNAL, 1: _TERMINAL}.get(sum(a.GetTotalNumHs() for a in ends))


def _sulfate_rows(m, medium, notes):
    from rdkit.Chem.rdChemReactions import ReactionFromSmarts
    from ._exam_workups import _row
    from .templates import synthesis_library

    template = _sulfate_scope(m)
    if not template or medium not in {"", "water", "h2o", "aqueous"}:
        notes.append("Acidic aqueous HgSO4 requires one unlabeled hydrocarbon monoalkyne "
                     "with a non-ring triple bond and at least one alkyl substituent. "
                      "Rings must be isolated 5–7 membered rings; arenes require a saturated spacer.")
        return []
    products = {}
    reaction = ReactionFromSmarts(synthesis_library[template])
    for product, in reaction.RunReactants((m,)):
        Chem.SanitizeMol(product)
        sites = {a.GetIntProp("old_mapno"): (0, a.GetIntProp("react_atom_idx"))
                 for a in product.GetAtoms() if a.HasProp("old_mapno")}
        products.setdefault(Chem.MolToSmiles(product), sites)
    if template == _TERMINAL:
        reason = ("Markovnikov hydration places oxygen on the substituted carbon; "
                  "the enol tautomerizes to a methyl ketone.")
    elif len(products) == 1:
        reason = "Equivalent alkyne ends give the same ketone after tautomerization."
    else:
        reason = "Either internal carbon can receive oxygen; the two ketones are unranked."
    notes.append(reason)
    if any(a.GetIsAromatic() for a in m.GetAtoms()):
        notes.append("Assume the separated aromatic ring survives the acidic hydration conditions.")
    notes.append("Formal aqueous Hg(II) activation and water capture are combined. Sulfate and "
                 "bisulfate are spectators; ligand exchange and enol geometry are not assigned.")
    rows = []
    for smiles, sites in products.items():
        row = _row(smiles, _HYDRATION, template, reason,
                   "No new stereocenter; enol geometry is not assigned.",
                   {"net_inputs": "O", "coproducts": ()})
        row.update(sites=sites, priority=int(len(products) == 1))
        rows.append(row)
    return rows


def _sulfate_carbons(m, row):
    template = _sulfate_scope(m)
    if (not template or row.template != template or row.mechanism != _HYDRATION
            or row.changes.get("net_inputs") != "O" or row.changes.get("coproducts") != ()):
        return None
    terminal = template == _TERMINAL
    pattern = "[CH]#[C]-C" if terminal else "C-[C]#[C]-C"
    for match in m.GetSubstructMatches(Chem.MolFromSmarts(pattern), uniquify=False):
        if row.sites == {i: (0, j) for i, j in enumerate(match, 1)}:
            return match[1], match[0 if terminal else 2]
    return None


def _sulfate_endpoint(m, row):
    """Rebuild the net carbonyl directly, without the reaction SMARTS or replay."""
    pair = _sulfate_carbons(m, row)
    if not pair:
        return None, _HYDRATION, "Substrate, template or sites do not match sulfate hydration."
    c, alpha = pair
    graph = Chem.RWMol(m)
    graph.GetBondBetweenAtoms(c, alpha).SetBondType(Chem.BondType.SINGLE)
    graph.ReplaceAtom(alpha, Chem.Atom(6))
    graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    Chem.SanitizeMol(graph)
    return graph.GetMol(), _HYDRATION, f"Add O at C[{c}] and two H at C[{alpha}]."


def _sulfate_path(m, row):
    """Formal ionic ledger: sulfate and bisulfate remain spectators throughout."""
    pair = _sulfate_carbons(m, row)
    if not pair:
        raise ValueError("Substrate, template or sites do not match sulfate hydration.")
    c, alpha = pair
    target, = row.products
    water = m.GetNumAtoms()
    base, acid, hg = water + 1, water + 2, water + 3
    extras = ["O", "[OH3+]", "[Hg+2]", "O=S(=O)([O-])[O-]", "O=S(=O)([O-])O"]
    reagents = Chem.MolFromSmiles("O." + ".".join(extras))
    path = _Replay(Chem.CombineMols(m, reagents), [water, base, acid])
    path.step("Formal Hg(II) activation and water attack on the alkyne",
              ((c, alpha), (alpha, hg), 0.35), (water, (water, c), -0.35))
    path.proton("Water deprotonates the vinylmercury oxonium ion", water, base)
    h = path.hydrogen(base)
    path.step("Hydronium protonolyzes the C–Hg bond, releasing the enol and Hg(II)",
              ((alpha, hg), (alpha, h), 0.35), ((base, h), base, -0.35))
    path.enol_to_carbonyl(water, c, alpha, acid)
    if not path.matches(target, extras):
        raise ValueError("Sulfate hydration did not reproduce the ketone and catalyst fragments.")
    return path.steps


def _mercury_path(m, row):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings()
            or any(a.GetAtomicNum() != 6 or a.GetDegree() > 2 or a.GetFormalCharge()
                   or a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   for a in m.GetAtoms())
            or [b.GetBondType() for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
            != [Chem.BondType.TRIPLE]):
        raise ValueError("Requires one neutral, unlabeled straight-chain monoalkyne.")

    terminal = row.template == "terminal alkyne hydration"
    pattern = "[CH]#[C]-C" if terminal else "C-[C]#[C]-C"
    matches = m.GetSubstructMatches(Chem.MolFromSmarts(pattern), uniquify=False)
    if (row.mechanism != "alkyne hydration"
            or not (terminal or row.template == "internal alkyne hydration")
            or not any(row.sites == {i: (0, j) for i, j in enumerate(match, 1)}
                       for match in matches)):
        raise ValueError("Hydration template or sites do not match this alkyne.")
    target, = row.products
    c = row.sites[2][1]  # carbon receiving oxygen
    alpha = row.sites[1 if terminal else 3][1]
    water = m.GetNumAtoms()
    acid, acetate = water + 1, water + 2
    reagents = Chem.MolFromSmiles("O.[OH3+].[O-]C(C)=O")
    hg = water + reagents.GetNumAtoms()
    catalyst = Chem.MolFromSmiles("[Hg+]OC(C)=O")
    reagents = Chem.CombineMols(reagents, catalyst)
    path = _Replay(Chem.CombineMols(m, reagents), [water, acid])
    path.step("Formal Hg(II) addition and water attack on the activated alkyne",
              ((c, alpha), (alpha, hg), 0.35), (water, (water, c), -0.35))
    path.proton("Acetate removes a proton to give a vinylmercury enol", water, acetate)
    h = path.hydrogen(acetate)
    path.step("Formal protonolysis replaces HgOAc with H, releasing the enol",
              ((alpha, hg), (alpha, h), 0.35), ((acetate, h), acetate, -0.35))
    path.enol_to_carbonyl(water, c, alpha, acid)
    if not path.matches(target, ["[OH3+]", "CC(=O)[O-]", Chem.MolToSmiles(catalyst)]):
        raise ValueError("Hydration did not reproduce the selected ketone and catalyst fragments.")
    return path.steps
