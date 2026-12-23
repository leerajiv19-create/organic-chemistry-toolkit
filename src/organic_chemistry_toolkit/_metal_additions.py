"""Formal carbonyl couplings; no elementary transition-metal mechanism implied."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_ZN = "Zn"
_CR = "CrCl2, NiCl2"
_KEYS = {_ZN, _CR}
_CARBONYL = Chem.MolFromSmarts("[CX3;!$(C-[!#6])]=[OX1]")
_ALLYL = Chem.MolFromSmarts("[Br,I]-[CH2]-[CX3]=[CH2]")
_VINYL = Chem.MolFromSmarts("[Br,I]-[CX3]=[CH]-[CX4]")
_CARBAMATE = Chem.MolFromSmarts("[NX3;H0]C(=O)O[CX4]")


def _register(add, partners):
    add("Zn|zinc allylation", "zinc allylation",
        "Assume Barbier conditions: an allylic halide supplies the carbon that adds to C=O.",
        "Supply a primary allylic bromide or iodide with equivalent allyl ends after metal insertion. "
        "One aldehyde or ketone, optionally with an N-protecting carbamate. Assume aqueous workup.",
        "O=C1CCCCC1", "zinc allylation")
    partners[_ZN] = "C=CCBr"
    add("CrCl2, NiCl2|CrCl2/NiCl2|Nozaki-Hiyama-Kishi", "vinyl carbonyl coupling",
        "Intramolecular vinyl transfer to the carbonyl forms an allylic alcohol after workup.",
        "One acyclic vinyl bromide or iodide with a tethered aldehyde or ketone. Five- or six-membered "
        "closure only. Assumes a compatible vinyl geometry and subsequent aqueous workup.",
        r"O=CCC/C=C\I", "vinyl carbonyl coupling")


def _valid(m):
    return len(Chem.GetMolFrags(m)) == 1 and all(
        not (a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum())
        for a in m.GetAtoms())


def _closure(m, carbon, notes):
    matches = m.GetSubstructMatches(_VINYL)
    if len(matches) != 1 or m.GetRingInfo().NumRings():
        return None
    x, donor, other, tether = matches[0]
    chain = Chem.GetShortestPath(m, donor, carbon)
    if (len(chain) not in (5, 6) or chain[1:3] != (other, tether)
            or any(m.GetAtomWithIdx(i).GetHybridization() != Chem.HybridizationType.SP3 for i in chain[2:-1])):
        return None
    bond = m.GetBondBetweenAtoms(donor, other)
    refs = set(bond.GetStereoAtoms())
    if not refs or bond.GetStereo() == Chem.BondStereo.STEREOANY:
        notes.append("Vinyl geometry unspecified. Closure assumes the halide and tether are cis.")
    elif (bond.GetStereo() in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS)) != (
            (x in refs) == (tether in refs)):
        notes.append("Retentive vinyl transfer would require a small trans-cycloalkene. Closure withheld.")
        return None
    return x, donor


def _predict(m, key, medium, partner, notes):
    zinc = key == _ZN
    allowed = {"", "thf", "drythf", "ether", "diethylether"} if zinc else {"", "thf", "dmf", "dmso"}
    sites = m.GetSubstructMatches(_CARBONYL)
    if not _valid(m) or medium not in allowed or len(sites) != 1:
        return []
    c, o = sites[0]
    handles = {o}
    offset = 0
    if zinc:
        if not _valid(partner):
            return []
        matches = partner.GetSubstructMatches(_ALLYL)
        if len(matches) != 1:
            return []
        x, donor, _, _ = matches[0]
        if (any(a.GetAtomicNum() != 6 and a.GetIdx() != x for a in partner.GetAtoms())
                or len(partner.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) != 1):
            return []
        handles.update(m.GetSubstructMatch(_CARBAMATE))
        offset = m.GetNumAtoms()
        graph = Chem.RWMol(Chem.CombineMols(m, partner))
        name = "zinc allylation"
        inputs, salts = "[Zn].O", ("[Zn+2]",)
    else:
        pair = _closure(m, c, notes)
        if not pair:
            return []
        x, donor = pair
        handles.add(x)
        graph = Chem.RWMol(m)
        bond = next(b for b in graph.GetAtomWithIdx(donor).GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        name = "vinyl carbonyl coupling"
        inputs = "[Cr+2].[Cr+2].[Cl-].[Cl-].[Cl-].[Cl-].O"
        salts = ("[Cr+3]",) * 2 + ("[Cl-]",) * 4
    if any(a.GetAtomicNum() != 6 and a.GetIdx() not in handles for a in m.GetAtoms()):
        return []
    halide = graph.GetAtomWithIdx(offset + x).GetSymbol()
    graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    graph.AddBond(c, offset + donor, Chem.BondType.SINGLE)
    graph.RemoveAtom(offset + x)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    product = Chem.MolToSmiles(graph)
    notes.append("Formal electron and salt balance only. Water is reserved for workup. "
                 "Metal coordination, catalyst intermediates and facial preference are unresolved.")
    row = _row(product, name, name, f"Replace C–{halide} with a bond to carbonyl C[{c}].",
               "New alcohol configuration unspecified; existing remote centers retained.",
               {"metal_addition": True, "net_inputs": inputs,
                "coproducts": (*salts, f"[{halide}-]", "[OH-]")})
    row["sites"] = {1: (0, c), 2: (0, o), 3: (int(zinc), donor), 4: (int(zinc), x)}
    return [row]


def _endpoint(row, inputs, key):
    """Check the mapped sites using a separate reaction graph and match by origin."""
    zinc = key == _ZN
    if key not in _KEYS or len(inputs) != 1 + zinc:
        return None, "", "Unexpected coupling partner count."
    left = "[CX3:1]=[O:2]"
    right = "[C:3]-[Br,I]"
    rule = left + "." + right if zinc else "(" + left + "." + right + ")"
    rxn = rdChemReactions.ReactionFromSmarts(rule + ">>[C:1]([OH:2])[C:3]")
    for product, in rxn.RunReactants(tuple(inputs)):
        mapped = {a.GetIntProp("old_mapno"): (a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx"))
                  for a in product.GetAtoms() if a.HasProp("old_mapno")}
        if not all(row.sites.get(i) == mapped.get(i) for i in (1, 2, 3)):
            continue
        leaving = row.sites.get(4)
        if not leaving or leaving[0] != int(zinc):
            continue
        query = _ALLYL if zinc else _VINYL
        if not any(match[:2] == (leaving[1], mapped[3][1]) for match in inputs[-1].GetSubstructMatches(query)):
            continue
        Chem.SanitizeMol(product)
        if not zinc:
            # The reaction mapper may carry an acyclic E/Z flag onto the
            # small ring. The ring fixes that geometry; retain remote flags.
            for bond in product.GetBonds():
                if bond.IsInRingSize(5) or bond.IsInRingSize(6):
                    bond.SetStereo(Chem.BondStereo.STEREONONE)
            if not any(b.IsInRing() and b.GetBondType() == Chem.BondType.DOUBLE
                       for b in product.GetBonds()):
                continue
        return product, "zinc allylation" if zinc else "vinyl carbonyl coupling", "Net carbon transfer only."
    return None, "", "The carbonyl and donor sites do not support this coupling."
