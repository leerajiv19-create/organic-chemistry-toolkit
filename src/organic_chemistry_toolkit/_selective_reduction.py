"""Catalyst-dependent reductions. Net balances, not elementary metal mechanisms."""

from rdkit import Chem

from ._exam_workups import _row
from ._excess import _reduce_pi

_RH = "H2/RhCl(PPh3)3"
_ZN = "Zn/AcOH"
_CBS = {f"BH3.SMe2/catalytic ({hand})-2-methyl-CBS": hand for hand in ("S", "R")}
_KEYS = {_RH, _ZN, *_CBS}
_CBZ = Chem.MolFromSmarts("[NX3]-C(=O)-O-[CH2]-c1[cH][cH][cH][cH][cH]1")
_ALKENE = Chem.MolFromSmarts("C=C")
_KETONE = Chem.MolFromSmarts("[CX3;$(C([#6])([#6])=O)]=O")


def _register(add):
    add(_RH + "|H2/Wilkinson|H2/Wilkinson's catalyst|H2/RhCl(Ph3P)3",
        "homogeneous hydrogenation",
        "A dissolved rhodium complex must bind the alkene. Crowded double bonds can bind more "
        "slowly. Compare substitution at both carbons before choosing the initial site.",
        "Mild partial hydrogenation. Compare separate C=C sites, not exhaustive conversion. "
        "Only a clear terminal versus highly substituted contrast supports site selection.",
        "C=CCC(C)=CC", "Wilkinson hydrogenation")
    add(_ZN + "|Zn/HOAc|zinc/acetic acid", "reductive debromination",
        "Reduction beside the ketone can give a stabilized enolate, then protonation replaces Br by H.",
        "One alpha bromide on a CH or CH2 next to one ketone. Acetic acid is required. "
        "A remote alkyl bromide may survive. Vicinal dibromides can instead lose both bromines "
        "and are excluded. This is not carbonyl deoxygenation.",
        "CC(=O)CBr", "alpha debromination")
    for key, hand in _CBS.items():
        add(key + f"|({hand})-CBS/BH3|BH3/({hand})-CBS|BH3·SMe2/catalytic ({hand})-2-methyl-CBS",
            "asymmetric carbonyl reduction",
            "The ketone oxygen coordinates to the catalyst boron. Nitrogen binds borane. "
            "A less crowded arrangement can direct hydride to one carbonyl face.",
            "One ketone, dry THF then workup. Compare both faces; rank only simple aryl methyl "
            "ketones or clearly differentiated cyclic enones. Competing hydroboration and "
            "matched/mismatched substrate effects are not predicted.",
            "CC(=O)c1ccccc1", "CBS ketone reduction")


def _clean(m, elements):
    return len(Chem.GetMolFrags(m)) == 1 and not any(
        a.GetAtomicNum() not in elements or a.GetFormalCharge() or a.GetIsotope()
        or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())


def _balanced(m, product, reagents, extras):
    from .electron_flow import _inventory

    before = Chem.CombineMols(m, Chem.MolFromSmiles(reagents))
    after = Chem.MolFromSmiles(".".join([product, *extras]))
    if _inventory(before) != _inventory(after):
        raise ValueError("Unbalanced reduction or missing coproduct.")
    return dict(net_inputs=reagents, coproducts=extras)


def _implicit(m, sites):
    """Allow bracketed carbons to gain hydrogen on lowering the bond order."""
    graph = Chem.Mol(m)
    for i in sites:
        atom = graph.GetAtomWithIdx(i)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    graph.UpdatePropertyCache()
    return graph


def _rh(m, medium, temperature, notes):
    sites = m.GetSubstructMatches(_ALKENE)
    if (not _clean(m, {6, 8}) or not 1 <= len(sites) <= 4
            or len({i for pair in sites for i in pair}) != 2 * len(sites)
            or m.HasSubstructMatch(Chem.MolFromSmarts("C#C"))
            or m.HasSubstructMatch(Chem.MolFromSmarts("O-O"))
            or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]=O"))
            or medium not in {"", "benzene", "phh", "toluene", "ethanol", "etoh", "thf"}):
        return []
    counts = [sum(m.GetAtomWithIdx(i).GetDegree()-1 for i in pair) for pair in sites]
    accessible = [pair for pair, n in zip(sites, counts) if n <= 2]
    terminal = [pair for pair in accessible if any(m.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in pair)]
    strong = (len(sites) > 1 and len(accessible) == len(terminal) == 1
              and not any(m.GetAtomWithIdx(i).IsInRingSize(size)
                          for pair in sites for i in pair for size in (3, 4))
              and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C-C=C"))
              and (temperature is None or 0 <= temperature <= 35)
              and not any(m.GetAtomWithIdx(i).IsInRing() or any(
                  n.GetIdx() not in terminal[0] and (n.GetAtomicNum() != 6
                                                    or sum(x.GetAtomicNum() == 6 for x in n.GetNeighbors()) == 4
                                                    or n.GetHybridization() != Chem.HybridizationType.SP3)
                  for n in m.GetAtomWithIdx(i).GetNeighbors()) for i in terminal[0]))
    if strong:
        notes.append("Initial-site comparison: one accessible terminal bond versus only tri- or "
                     "tetrasubstituted competitors. Further reduction is possible.")
    rows = {}
    for (a, b), count in zip(sites, counts):
        if strong and (a, b) != terminal[0]:
            notes.append(f"C[{a}]=C[{b}] has {count} substituents; retained in the mild partial model.")
            continue
        for variant in _reduce_pi(_implicit(m, (a, b)), [(a, b)]):
            Chem.SanitizeMol(variant)
            product = Chem.MolToSmiles(variant)
            changes = _balanced(m, product, "[H][H]", [])
            changes.update(bond_order_changes=[(a, b, 2, 1)], substitution=count)
            row = _row(product, "homogeneous hydrogenation", "Wilkinson hydrogenation",
                       f"C[{a}]=C[{b}] has {count} substituents. Alkene binding, insertion into "
                       "a Rh–H bond and reductive elimination give net addition of one H2.",
                       "Syn delivery where geometry is known. No face preference.", changes)
            row["sites"] = {1: (0, a), 2: (0, b)}
            rows.setdefault(product, row)
    return list(rows.values())


def _zinc(m, medium):
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH,CH2]([Br])-[CX3]=O"))
    if (medium not in {"", "acoh", "hoac", "ch3cooh", "aceticacid"} or not _clean(m, {6, 8, 35})
            or len(sites) != 1 or len(m.GetSubstructMatches(_KETONE)) != 1
            or m.HasSubstructMatch(Chem.MolFromSmarts("Br-C-C-Br"))
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or m.HasSubstructMatch(Chem.MolFromSmarts("C=,#[C]"))):
        return []
    alpha, br, carbonyl, _ = sites[0]
    if any(a.GetAtomicNum() == 35 and a.GetIdx() != br and
           (a.GetNeighbors()[0].GetTotalNumHs() != 2 or any(
               n.GetIsAromatic() for n in a.GetNeighbors()[0].GetNeighbors())) for a in m.GetAtoms()):
        return []
    graph = Chem.RWMol(m)
    graph.ReplaceAtom(alpha, Chem.Atom(6))
    graph.RemoveAtom(br)
    Chem.SanitizeMol(graph)
    product = Chem.MolToSmiles(graph)
    changes = _balanced(m, product, "[Zn].CC(=O)O", ["[Zn+2]", "[Br-]", "CC(=O)[O-]"])
    changes.update(broken_bonds=[(alpha, br)], formed_bonds=[(alpha, "H")])
    row = _row(product, "reductive debromination", "alpha debromination",
               f"C[{alpha}] is adjacent to carbonyl C[{carbonyl}]. Break C–Br here, then protonate. "
               "The zinc salt is represented as separated ions for bookkeeping.",
               "The selected carbon becomes CH2 or CH3; remote configurations retained.", changes)
    row["sites"] = {1: (0, alpha), 2: (0, br), 3: (0, carbonyl)}
    return [row]


def _large_branch(m, c, branches):
    """Steric model only. Never substitute CIP rank for size."""
    if any(s.type == Chem.StereoType.Atom_Tetrahedral for s in Chem.FindPotentialStereo(m)):
        return None
    for large, small in (branches, branches[::-1]):
        if large.GetIsAromatic() and small.GetTotalNumHs() == 3:
            return large.GetIdx()
        if (large.GetHybridization() == Chem.HybridizationType.SP2 and large.GetDegree() == 3
                and not large.GetIsAromatic() and small.GetTotalNumHs() == 2
                and any(len(r) in (5, 6) and {c, large.GetIdx(), small.GetIdx()} <= set(r)
                        for r in m.GetRingInfo().AtomRings())):
            return large.GetIdx()
    return None


def _cbs(m, hand, medium, temperature, notes):
    pairs = m.GetSubstructMatches(_KETONE)
    if (not _clean(m, {6, 8, 35}) or medium not in {"", "thf", "drythf"}
            or len(pairs) != 1 or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or m.HasSubstructMatch(Chem.MolFromSmarts("C#C"))):
        return []
    c, o = pairs[0]
    if any(a.GetAtomicNum() == 35 and not (
            a.GetNeighbors()[0].GetHybridization() == Chem.HybridizationType.SP2
            and not a.GetNeighbors()[0].GetIsAromatic()
            and m.GetBondBetweenAtoms(a.GetNeighbors()[0].GetIdx(), c)) for a in m.GetAtoms()):
        return []
    alkenes = m.GetSubstructMatches(_ALKENE)
    if alkenes and (len(alkenes) > 1 or not any(m.GetBondBetweenAtoms(i, c) for i in alkenes[0])):
        return []
    branches = [a for a in m.GetAtomWithIdx(c).GetNeighbors() if a.GetIdx() != o]
    large = _large_branch(m, c, branches) if temperature is None or -30 <= temperature <= 25 else None
    graph = _implicit(m, (c, o))
    graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    center = graph.GetAtomWithIdx(c)
    reason = f"Hydride adds to C[{c}]; workup protonates O[{o}]."
    if large is not None:
        # Reference order O, large, small, H. Invert for an odd permutation
        # into the actual graph neighbor order, then mirror for the R catalyst.
        order = [a.GetIdx() for a in center.GetNeighbors()]
        small, = [a.GetIdx() for a in branches if a.GetIdx() != large]
        perm = [order.index(i) for i in (o, large, small)]
        odd = sum(v > u for i, v in enumerate(perm) for u in perm[i+1:]) % 2
        reason += (f" Treat the conjugated branch C[{large}] as larger than C[{small}]. "
                   f"The ({hand}) catalyst places it in the less crowded pocket.")
    else:
        notes.append("Branch size, substrate stereochemistry or conditions do not support a face ranking.")
    rows = {}
    for clockwise, tag in enumerate((Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW)):
        center.SetChiralTag(tag)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        product = Chem.MolToSmiles(graph)
        changes = _balanced(m, product, "[BH3].O", ["[BH2]O"])
        changes.update(bond_order_changes=[(c, o, 2, 1)], large_branch=large)
        Chem.AssignCIPLabels(graph)
        label = center.GetProp("_CIPCode") if center.HasProp("_CIPCode") else "unassigned"
        row = _row(product, "asymmetric carbonyl reduction", "CBS ketone reduction", reason,
                   f"Product C[{c}] (input index): {label}. CIP is calculated after hydride delivery.", changes)
        row["sites"] = {1: (0, c), 2: (0, o)}
        if large is not None:
            row["within"] = int(bool(clockwise) == ((hand == "S") ^ bool(odd)))
        rows.setdefault(product, row)
    notes.append("BH3 and water represent one hydride transfer and formal workup. BH2OH is a "
                 "bookkeeping fragment, not an isolated boron product. No ee is estimated.")
    return list(rows.values())


def _predict(m, key, medium, temperature, notes):
    if key == _RH:
        return _rh(m, medium, temperature, notes)
    if key == _ZN:
        return _zinc(m, medium)
    return _cbs(m, _CBS[key], medium, temperature, notes)


def _cbz(m, medium, notes, *, excess=False):
    """One N-Cbz group, optionally one alkene that reduces to two methylenes."""
    hits = m.GetSubstructMatches(_CBZ)
    alkenes = m.GetSubstructMatches(_ALKENE)
    if (len(hits) != 1 or not _clean(m, {6, 7, 8}) or len(alkenes) > 1
            or medium not in {"", "meoh", "methanol", "etoh", "ethanol", "etoac", "etoac/acoh",
                              "ethylacetate", "acoh", "aceticacid"}
            or any(m.GetAtomWithIdx(i).GetTotalNumHs() < 1 for pair in alkenes for i in pair)
            or m.HasSubstructMatch(Chem.MolFromSmarts("C#*"))):
        return []
    n, c, ox, o, benzyl, *_ = hits[0]
    attached = [a for a in m.GetAtomWithIdx(n).GetNeighbors() if a.GetIdx() != c]
    if (not attached or m.HasSubstructMatch(Chem.MolFromSmarts("N-[CH2]-c"))
            or any(a.GetAtomicNum() != 6 or not (a.GetIsAromatic() or
                   a.GetHybridization() == Chem.HybridizationType.SP3) for a in attached)):
        return []
    # Permit ordinary alkyl esters and pyridine nitrogens, not additional
    # hydrogenolysis handles, reducible heteroatoms or carbonyls.
    allowed = {ox, o}
    for _, first, second, _ in m.GetSubstructMatches(Chem.MolFromSmarts("C(=O)O[CH3,$([CH2][CH3])]")):
        allowed.update((first, second))
    if any((a.GetAtomicNum() == 8 and a.GetIdx() not in allowed)
           or (a.GetAtomicNum() == 7 and a.GetIdx() != n and not a.GetIsAromatic()) for a in m.GetAtoms()):
        return []
    deprotected = Chem.RWMol(m)
    deprotected.RemoveBond(n, c)
    deprotected.ReplaceAtom(n, Chem.Atom(7))
    rows = []
    for pair in [None, *alkenes]:
        if excess and alkenes and pair is None:
            continue
        graph = Chem.RWMol(_implicit(deprotected, pair or ()))
        if pair:
            bond = graph.GetBondBetweenAtoms(*pair)
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
        for i in sorted(hits[0][1:], reverse=True):
            graph.RemoveAtom(i)
        Chem.SanitizeMol(graph)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        product = Chem.MolToSmiles(graph)
        changes = _balanced(m, product, ".".join(["[H][H]"] * (1 + bool(pair))), ["Cc1ccccc1", "O=C=O"])
        changes.update(broken_bonds=[(o, benzyl), (n, c)], H2_equivalents=1 + bool(pair))
        if pair:
            changes["bond_order_changes"] = [(*pair, 2, 1)]
        reason = (f"Hydrogenolysis cleaves O[{o}]–C[{benzyl}], releasing toluene. "
                  "The carbamic acid loses CO2 to give the free amine.")
        if pair:
            reason += f" Reduction of C[{pair[0]}]=C[{pair[1]}] consumes another H2."
        row = _row(product, "Cbz hydrogenolysis", "Cbz removal and hydrogenation" if pair else "Cbz removal",
                   reason, "Remote configurations retained; no new stereocenter.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate((n, c, o, benzyl, *(pair or ())), 1)}
        rows.append(row)
    notes.append("Report the neutral amine after workup. Cbz loss consumes one H2 and releases "
                 "toluene and CO2. Final fragments do not establish reaction order.")
    return rows
