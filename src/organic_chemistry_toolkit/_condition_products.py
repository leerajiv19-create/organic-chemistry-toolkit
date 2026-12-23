"""Bounded net products under explicit workup or complete conversion assumptions."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row
from ._advanced_families import _IMIDE_CLEAVAGE, _PHTHAL, _PHTHAL_PRODUCTS

_IMIDE = "hydrazine then workup"
_AMIDES = {"Cl2/NaOH/H2O": "Cl", "Br2/NaOH/H2O": "Br"}
_REDUCE = "H2/Lindlar (sufficient)"
_DIAZO = "aryl diazonium hydrolysis"
_DIAZONIUM = Chem.MolFromSmarts("[c]-[N+]#N")
_NITRILE = "hot aqueous hydroxide (nitrile)"
_CARBIDE = "one equivalent calcium carbide"
_KEYS = {*_AMIDES, _IMIDE, _REDUCE, _DIAZO, _NITRILE, _CARBIDE}
_NET = {
    _NITRILE: ("basic nitrile hydrolysis", "[C:1]#[N]", "[C:1](=O)[O-]", "[OH-].O", ("N",)),
    _CARBIDE: ("carbide monoalkylation", "[CH2:1]Br", "[CH2:1]C#[C-]", "[C-]#[C-]", ("[Br-]",)),
}
_AMIDE = "[#6:1][C:2](=[O:3])[NH2:4]"


def _register(add):
    add(_NITRILE, _NET[_NITRILE][0], "Hydroxide and water hydrolyze the nitrile through an amide. "
        "The original nitrile carbon becomes the carboxylate carbon.",
        "Assume prolonged heating and complete hydrolysis. No acid workup. Counterion omitted; "
        "remote ketones are drawn unchanged, without assessing enolization or condensation.",
        "CCCC#N", _NET[_NITRILE][0])
    add(_CARBIDE, _NET[_CARBIDE][0], "One end of the carbide dianion displaces bromide by SN2. "
        "The other end remains an acetylide.",
        "Formal dry monoalkylation of a primary alkyl bromide; omit Ca2+. No protonation, "
        "solubility or competition with further alkylation modeled.", "CCCCBr", _NET[_CARBIDE][0])
    add(_DIAZO, "diazonium hydrolysis", "Aryl diazonium loses N2; water supplies the phenolic oxygen.",
        "One aryl diazonium cation, without the counterion. Assume aqueous warming; "
        "no rate prediction or radical pathway comparison.", "N#[N+]c1ccc(C)cc1", "diazonium hydrolysis")
    for key in _AMIDES:
        add(key, "Hofmann rearrangement",
            "A primary amide rearranges through an isocyanate. Hydrolysis removes the carbonyl carbon.",
            "Simple primary amides. Sufficient aqueous base; neutral amine and carbonate convention.",
            "CCC(=O)N", "Hofmann rearrangement")
    add(_IMIDE, "imide cleavage", "Hydrazine traps both acyl groups, releasing an amine or alkoxyamine.",
        "N-alkyl or N-alkoxyphthalimides; neutral fragments after workup. No other reactive groups.",
        "CCN1C(=O)c2ccccc2C1=O", _IMIDE_CLEAVAGE)
    add(_REDUCE, "partial reduction", "Syn addition of one hydrogen molecule per triple bond.",
        "Multiple acyclic internal alkynes. Sufficient hydrogen; idealized retention of existing "
        "alkenes. No rate, isomerization or overreduction model.", "CC#CC#CC", "Lindlar reduction")


def _reduce(m, notes):
    matches = m.GetSubstructMatches(Chem.MolFromSmarts("[#6]-[C]#!@[C]-[#6]"))
    if (len(matches) < 2 or len(matches) != len(m.GetSubstructMatches(Chem.MolFromSmarts("C#C")))
            or any(a.GetAtomicNum() != 6 and not (a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1)
                   for a in m.GetAtoms())):
        return []
    graph = Chem.RWMol(m)
    for left, a, b, right in matches:
        bond = graph.GetBondBetweenAtoms(a, b)
        bond.SetBondType(Chem.BondType.DOUBLE)
        if bond.GetBeginAtomIdx() != a:
            left, right = right, left
        bond.SetStereoAtoms(left, right)
        bond.SetStereo(Chem.BondStereo.STEREOZ)
    Chem.SanitizeMol(graph)
    Chem.SetDoubleBondNeighborDirections(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    notes.append("Assuming enough hydrogen to semihydrogenate each alkyne. Partial conversion "
                 "and changes at existing alkenes are not excluded experimentally.")
    return [_row(Chem.MolToSmiles(graph), "partial reduction", "Lindlar reduction",
                 "Each internal alkyne accepts one equivalent of hydrogen.",
                 "Syn delivery gives Z at each new double bond; retain existing geometry.",
                 {"polyyne": matches, "net_inputs": ".".join(["[H][H]"] * len(matches)), "coproducts": ()})]


def _predict(m, key, medium, notes):
    if key == _DIAZO:
        matches = m.GetSubstructMatches(_DIAZONIUM)
        if (len(matches) != 1 or len(Chem.GetMolFrags(m)) != 1 or medium not in {"", "water", "h2o", "aqueous"}
                or any(a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                       or (a.GetFormalCharge() and a.GetIdx() != matches[0][1])
                       or (a.GetIsotope() and a.GetIdx() in matches[0][1:]) for a in m.GetAtoms())):
            return []
        rx = rdChemReactions.ReactionFromSmarts("[c:1][N+]#N>>[c:1]O")
        product, = rx.RunReactants((m,))[0]
        Chem.SanitizeMol(product)
        row = _row(Chem.MolToSmiles(product), "diazonium hydrolysis", "diazonium hydrolysis",
                   "Assuming warming in water. Cold storage need not give immediate substitution.",
                   "The reacting aromatic carbon remains planar.",
                   {"diazonium": matches[0], "net_inputs": "O.O", "coproducts": ("N#N", "[OH3+]")})
        row["sites"] = {1: (0, matches[0][0])}
        return [row]
    if (len(Chem.GetMolFrags(m)) != 1 or any(a.GetFormalCharge() or a.GetNumRadicalElectrons()
                                             or a.GetAtomMapNum() for a in m.GetAtoms())):
        return []
    if key == _REDUCE:
        return _reduce(m, notes)
    if key in _NET:
        kind, query, product, inputs, extras = _NET[key]
        if key == _CARBIDE:
            if (medium not in {"", "ether", "dryether", "thf", "drythf"}
                    or not m.HasSubstructMatch(Chem.MolFromSmarts("[CH3,CH2]-[CH2]-Br"))
                    or any(a.GetAtomicNum() not in (6, 35) or a.GetHybridization() != Chem.HybridizationType.SP3
                           for a in m.GetAtoms())):
                return []
        elif (medium not in {"", "h2o", "water", "aqueous"}
              or not m.HasSubstructMatch(Chem.MolFromSmarts("[#6]C#N"))
              or any(a.GetAtomicNum() not in (6, 7, 8) for a in m.GetAtoms())
              or m.HasSubstructMatch(Chem.MolFromSmarts("[O]-[O]"))
              or m.HasSubstructMatch(Chem.MolFromSmarts("[O;r3]"))
              or m.HasSubstructMatch(Chem.MolFromSmarts("[CH,CH2]=O"))
              or m.HasSubstructMatch(Chem.MolFromSmarts("[OH]CC#N"))
              or m.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[O]"))):
            return []
        if (any(a.GetIsotope() for a in m.GetAtoms())
                or sum(a.GetAtomicNum() in (7, 35) for a in m.GetAtoms()) != 1):
            return []
        site = m.GetSubstructMatch(Chem.MolFromSmarts(query))
        rule = rdChemReactions.ReactionFromSmarts(query + ">>" + product)
        (target,), = rule.RunReactants((m,))
        Chem.SanitizeMol(target)
        row = _row(Chem.MolToSmiles(target), kind, kind, "Stop at the anion before workup.",
                   "Retain remote configurations.", {"anion_site": site, "net_inputs": inputs,
                                                       "coproducts": extras})
        row["sites"] = {1: (0, site[0])}
        return [row]
    if any((key != _IMIDE and a.GetIsotope()) or a.GetAtomicNum() not in (6, 7, 8) for a in m.GetAtoms()):
        return []
    if key == _IMIDE:
        if medium not in {"", "water", "etoh", "meoh", "ethanol", "methanol"}:
            return []
        query = _PHTHAL
        # Keep acyl atom origins even though both N atoms come from hydrazine.
        product = _PHTHAL_PRODUCTS
        kind, name = "imide cleavage", _IMIDE_CLEAVAGE
        inputs, extras = "NN", ()
    else:
        if medium not in {"", "water", "aqueous", "h2o"}:
            return []
        query = _AMIDE
        product = "[*:1][NH2:4]"
        kind = name = "Hofmann rearrangement"
        x = _AMIDES[key]
        inputs = x + x + ".[OH-]" * 4
        extras = (f"[{x}-]", f"[{x}-]", "O=C([O-])[O-]", "O", "O")
    hit = m.GetSubstructMatch(Chem.MolFromSmarts(query))
    if not hit:
        return []
    for atom in m.GetAtoms():
        if atom.GetIdx() in hit or atom.GetAtomicNum() == 6:
            continue
        # Allow ordinary spectator ethers and pyridine-like ring nitrogens.
        if key == _IMIDE and (
            (atom.GetAtomicNum() == 8 and atom.GetDegree() == 2 and not atom.IsInRingSize(3)
             and all(n.GetAtomicNum() == 6 and n.GetHybridization() == Chem.HybridizationType.SP3
                     for n in atom.GetNeighbors()))
            or (atom.GetAtomicNum() == 7 and atom.GetIsAromatic() and not atom.GetTotalNumHs())
        ):
            continue
        return []
    if any(b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
           and 8 not in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()) for b in m.GetBonds()):
        return []
    # Unmapped departing amide carbon and oxygen are counted in the inorganic ledger.
    rule = query.replace("[C:2](=[O:3])", "C(=O)") if key in _AMIDES else query
    rx = rdChemReactions.ReactionFromSmarts(rule + ">>" + product)
    parts = rx.RunReactants((m,))[0]
    for part in parts:
        Chem.SanitizeMol(part)
    products = tuple(Chem.MolToSmiles(part) for part in parts)
    row = _row(products[0], kind, name, "Assume complete reaction followed by neutral isolation.",
               "No bond inversion at the alkyl group.", {"nitrogen_workup": hit, "net_inputs": inputs,
                                                          "coproducts": extras})
    row["products"] = products
    return [row]


def _endpoint(m, row, key):
    """Rebuild with bond edits rather than using the prediction SMARTS products."""
    graph = Chem.RWMol(m)
    invalid = None, "", "Inconsistent sites or reagent inventory."
    if key in _NET:
        kind, query, _, inputs, extras = _NET[key]
        site = row.changes.get("anion_site")
        if (site not in m.GetSubstructMatches(Chem.MolFromSmarts(query))
                or row.sites != {1: (0, site[0])} or row.changes.get("net_inputs") != inputs
                or row.changes.get("coproducts") != extras):
            return invalid
        carbon, leaving = site
        nitrile = key == _NITRILE
        element = 8 if nitrile else 6
        graph.ReplaceAtom(leaving, Chem.Atom(element))
        end = Chem.Atom(element)
        end.SetFormalCharge(-1)
        if nitrile:
            graph.GetBondBetweenAtoms(carbon, leaving).SetBondType(Chem.BondType.DOUBLE)
            graph.AddBond(carbon, graph.AddAtom(end), Chem.BondType.SINGLE)
        else:
            graph.AddBond(leaving, graph.AddAtom(end), Chem.BondType.TRIPLE)
    elif key == _DIAZO:
        site = row.changes.get("diazonium")
        if (site not in m.GetSubstructMatches(_DIAZONIUM) or row.sites.get(1) != (0, site[0])
                or row.changes.get("net_inputs") != "O.O"
                or row.changes.get("coproducts") != ("N#N", "[OH3+]")):
            return invalid
        _, n, end = site
        graph.ReplaceAtom(n, Chem.Atom(8))
        graph.RemoveAtom(end)
        kind = "diazonium hydrolysis"
    elif key == _REDUCE:
        kind = "partial reduction"
        bonds = [b for b in m.GetBonds() if b.GetBondType() == Chem.BondType.TRIPLE]
        if len(bonds) < 2 or row.changes.get("net_inputs") != ".".join(["[H][H]"] * len(bonds)):
            return invalid
        for bond in bonds:
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            if a.GetDegree() != 2 or b.GetDegree() != 2:
                return invalid
            refs = [next(n.GetIdx() for n in end.GetNeighbors() if n.GetIdx() != other.GetIdx())
                    for end, other in ((a, b), (b, a))]
            new = graph.GetBondWithIdx(bond.GetIdx())
            new.SetBondType(Chem.BondType.DOUBLE)
            new.SetStereoAtoms(*refs)
            new.SetStereo(Chem.BondStereo.STEREOCIS)
        Chem.SetDoubleBondNeighborDirections(graph)
    else:
        hit = row.changes.get("nitrogen_workup")
        if not hit or hit not in m.GetSubstructMatches(Chem.MolFromSmarts(_PHTHAL if key == _IMIDE else _AMIDE)):
            return invalid
        if key == _IMIDE:
            kind = "imide cleavage"
            if row.changes.get("net_inputs") != "NN" or row.changes.get("coproducts") != ():
                return invalid
            _, n, first, *_, last, _ = hit
            graph.GetAtomWithIdx(n).SetNumExplicitHs(2)
            for c in (first, last):
                graph.RemoveBond(n, c)
            x, y = graph.AddAtom(Chem.Atom(7)), graph.AddAtom(Chem.Atom(7))
            for a, b in ((first, x), (x, y), (y, last)):
                graph.AddBond(a, b, Chem.BondType.SINGLE)
        else:
            kind = "Hofmann rearrangement"
            _, c, o, n = hit
            graph.ReplaceAtom(c, Chem.Atom(7))
            for i in sorted((o, n), reverse=True):
                graph.RemoveAtom(i)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, kind, "Checked product graph and surviving stereochemistry; net conversion only."
