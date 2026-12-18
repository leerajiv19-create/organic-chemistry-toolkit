"""Silver carbonate oxidation and trapping of a hydroxy aldehyde."""

from rdkit import Chem

from ._exam_workups import _row

_KEY = "Ag2CO3 on Celite"
_CYCLE = "oxidative lactonization"
_SINGLE = "Fetizon alcohol oxidation"
_OH = Chem.MolFromSmarts("[CX4;H1,H2]-[OH]")
_ACTIVATED = Chem.MolFromSmarts("[CX4]([OH])-[c,$(C=C)]")


def _register(add):
    add(_KEY + "|Ag2CO3/Celite|Fetizon|Fétizon|Fetizon's reagent",
        "alcohol oxidation",
        "Silver carbonate oxidizes a primary or secondary alcohol to a carbonyl. "
        "A nearby OH can trap an aldehyde as a cyclic hemiacetal (lactol). "
        "A second oxidation then gives a cyclic ester (lactone).",
        "Assume heated benzene or toluene. One alcohol or a diol along a two- to "
        "six-carbon chain. Mixed diols can give competing hydroxy ketones.",
        "OCCC(=C)CO", _CYCLE, _SINGLE)


def _oxidize(graph, c, o):
    graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
    graph.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return Chem.MolToSmiles(graph)


def _predict(m, medium, temperature, notes):
    sites = m.GetSubstructMatches(_OH)
    if (medium not in {"", "benzene", "phh", "toluene"}
            or temperature is not None and not 70 <= temperature <= 115
            or len(Chem.GetMolFrags(m)) != 1 or len(sites) not in (1, 2)
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != len(sites)
            or m.HasSubstructMatch(Chem.MolFromSmarts("C#C"))):
        return []
    closure = False
    if len(sites) == 2:
        a, b = (c for c, _ in sites)
        if a == b:
            return []
        chain = Chem.GetShortestPath(m, a, b)
        if (len(chain) > 6 or len(chain) > 2 and any(m.GetAtomWithIdx(i).IsInRing() for i in chain)
                or any(m.GetBondBetweenAtoms(i, j).GetBondType() != Chem.BondType.SINGLE
                       for i, j in zip(chain, chain[1:]))):
            return []
        closure = len(chain) >= 4 and any(m.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in (a, b))
        if closure:
            notes.append("A primary alcohol can oxidize to an aldehyde and close a ring. "
                         "The temporary lactol configuration disappears on oxidation.")
        else:
            notes.append("Compare single oxidations. No five- to seven-membered lactone pathway here.")
    activated = {hit[0] for hit in m.GetSubstructMatches(_ACTIVATED)}
    rows = {}
    for c, o in sites:
        graph = Chem.RWMol(m)
        for pair in sites:
            for i in pair:
                atom = graph.GetAtomWithIdx(i)
                atom.SetNoImplicit(False)
                atom.SetNumExplicitHs(0)
        product = _oxidize(graph, c, o)
        changes = dict(bond_order_changes=[(c, o, 1, 2)])
        reason = f"Oxidize the alcohol at C[{c}] to a carbonyl."
        name = _SINGLE
        mapped = [c, o]
        primary = m.GetAtomWithIdx(c).GetTotalNumHs() == 2
        if closure and primary:
            name = _CYCLE
            other, ring_o = next(pair for pair in sites if pair[0] != c)
            mapped.extend((other, ring_o))
            graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
            graph.AddBond(c, ring_o, Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            steps = [dict(template="Hydroxy aldehyde", product=product),
                     dict(template="Cyclic hemiacetal", product=Chem.MolToSmiles(graph))]
            product = _oxidize(graph, c, o)
            steps.append(dict(template="Oxidize the lactol", product=product))
            changes.update(formed_bonds=[(c, ring_o)], steps=steps)
            reason += (f" O[{ring_o}] closes a {len(chain)+1}-membered ring at C[{c}]. "
                       "Oxidize the lactol OH to the ester carbonyl.")
        elif closure:
            reason += " Oxidizing the secondary alcohol gives a hydroxy ketone instead of an aldehyde."
        elif len(sites) == 2 and not primary:
            reason += " A simple secondary alcohol usually oxidizes faster than a simple primary one."
        if c in activated:
            reason += " An allylic or benzylic alcohol can oxidize faster than a simple primary one."
        row = _row(product, "alcohol oxidation", name, reason,
                   "The carbonyl carbon is planar. Retain remote configurations.", changes)
        row["sites"] = {k: (0, i) for k, i in enumerate(mapped, 1)}
        row["within"] = 2 if c in activated else int(not primary and not closure)
        rows.setdefault(product, row)
    return list(rows.values())
