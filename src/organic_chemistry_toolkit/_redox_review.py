"""Independent net redox edits. No predictor templates, rankings or arrow replay."""

from rdkit import Chem


_MILD = {"PCC": "PCC", "NaOCl/AcOH": "hypochlorite"}
_DIRECT = {"NaBH4": "hydride addition", "NaBH4 (excess)": "hydride addition",
           "LiAlH4": "hydride reduction", "DIBAL-H": "partial reduction"}
_LUCHE = "NaBH4/CeCl3"
_CONJUGATE = "enone conjugate hydride reduction"
_OXIDANTS = {*_MILD, "Swern", "DMP"}
_INVALID = None, "", "Check redox reagent, substrate class, reported atoms and extent."


def _sites(mol, oxidation):
    """Classify by carbon ligands; exclude acyl derivatives and hemiacetals."""
    pattern = "[CX4;+0]-[OH;D1;+0]" if oxidation else "[CX3;+0]=[O;D1;+0]"
    for c, o in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)):
        atom = mol.GetAtomWithIdx(c)
        others = [a.GetAtomicNum() for a in atom.GetNeighbors() if a.GetIdx() != o]
        carbons = others.count(6)
        if (carbons in (1, 2) and set(others) <= {1, 6}
                and atom.GetTotalNumHs(includeNeighbors=True) == (3 if oxidation else 2) - carbons
                and (not oxidation or atom.GetTotalNumHs())):
            yield (c, o), carbons


def _mapped(row, indices):
    return row.sites == {n: (0, i) for n, i in enumerate(indices, 1)}


def _edit(mol, pairs, mechanism, oxidation=False):
    graph = Chem.RWMol(mol)
    for i, j in pairs:
        bond = graph.GetBondBetweenAtoms(i, j)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondType(Chem.BondType.DOUBLE if oxidation else Chem.BondType.SINGLE)
        for index in (i, j):
            atom = graph.GetAtomWithIdx(index)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            # Bracketed isotope atoms do not recalculate their H counts.
            atom.SetNumExplicitHs(mol.GetAtomWithIdx(index).GetTotalNumHs() + (-1 if oxidation else 1))
            atom.SetNoImplicit(True)
    if Chem.SanitizeMol(graph, catchErrors=True):
        return _INVALID
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, mechanism, "Net redox site and retained structure only; no face or pathway preference."


def _alkylated(inputs, row):
    """Rebuild the isolated ketone from the reported sites before adding H2."""
    mechanism = "enolate C-alkylation then ketone reduction"
    if len(inputs) != 2 or row.template != mechanism or len(row.products) != 1:
        return _INVALID
    mol, partner = inputs
    carbonyls = list(_sites(mol, False))
    leaving = partner.GetSubstructMatches(Chem.MolFromSmarts("[Br,I]-[CH3,CH2]"))
    if len(carbonyls) != 1 or len(leaving) != 1:
        return _INVALID
    ((c, o), count), = carbonyls
    (x, donor), = leaving
    for neighbor in mol.GetAtomWithIdx(c).GetNeighbors():
        alpha = neighbor.GetIdx()
        if (count != 2 or neighbor.GetHybridization() != Chem.HybridizationType.SP3
                or not neighbor.GetTotalNumHs() or row.sites != {
                    1: (0, alpha), 2: (0, c), 3: (0, o), 4: (1, donor), 5: (1, x)}
                or row.changes.get("bond_order_changes") != [(c, o, 2, 1)]):
            continue
        chain = Chem.RWMol(partner)
        chain.RemoveAtom(x)
        graph = Chem.RWMol(mol)
        graph.InsertMol(chain)
        graph.AddBond(alpha, mol.GetNumAtoms() + donor - int(x < donor), Chem.BondType.SINGLE)
        atom = graph.GetAtomWithIdx(alpha)
        atom.SetNumExplicitHs(neighbor.GetTotalNumHs() - 1)
        atom.SetNoImplicit(True)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if Chem.SanitizeMol(graph, catchErrors=True):
            return _INVALID
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        if Chem.MolToSmiles(graph) != row.changes.get("isolated_ketone"):
            return _INVALID
        return _edit(graph, [(c, o)], mechanism)
    return _INVALID


def _endpoint(inputs, row, key):
    """Return None for unrelated chemistry sharing a reagent profile."""
    name = row.template
    oxidation = key in _OXIDANTS
    if not oxidation and key != _LUCHE and not (
            key in _DIRECT and name in {
                "NaBH4 ketone reduction", "NaBH4 aldehyde reduction", "LiAlH4 ketone reduction",
                "LiAlH4 aldehyde reduction", "DIBAL-H ketone reduction", "polycarbonyl reduction",
                _CONJUGATE}):
        return None
    if len(inputs) != 1 or len(row.products) != 1:
        return _INVALID
    mol, = inputs
    sites = dict(_sites(mol, oxidation))
    if not sites:
        return _INVALID
    if key in {"DMP", "Swern"}:
        # These single-alcohol profiles record a bond edit rather than a site map.
        c, o = next(iter(sites))
        if (name != f"{key} alcohol oxidation" or row.sites or len(sites) != 1
                or len(Chem.GetMolFrags(mol)) != 1
                or any(a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                       or (a.GetAtomicNum() != 6 and a.GetIdx() != o)
                       for a in mol.GetAtoms())):
            return _INVALID
        if row.changes.get("bond_order_changes") != [(c, o, 1, 2)]:
            return _INVALID
        return _edit(mol, sites, "alcohol oxidation", True)
    if oxidation:
        for pair, count in sites.items():
            kind = "primary" if count == 1 else "secondary"
            if name == f"{_MILD[key]} {kind} alcohol oxidation" and _mapped(row, pair):
                return _edit(mol, [pair], "oxidation", True)
        return _INVALID

    if key == _LUCHE or name == _CONJUGATE:
        # Read the conjugated chain from the substrate. Luche changes C=O;
        # the separate NaBH4 conjugate candidate changes C=C instead.
        if (key, name) not in {(_LUCHE, "Luche reduction"), ("NaBH4", _CONJUGATE)}:
            return _INVALID
        chain = "[#6]-C(=O)-C=C" if key == _LUCHE else "[#6]-C(=O)-[CH]=[CH]-[#6]"
        for other, c, o, alpha, beta, *end in mol.GetSubstructMatches(
                Chem.MolFromSmarts(chain), uniquify=False):
            if sites.get((c, o)) != 2:
                continue
            if key == _LUCHE:
                if _mapped(row, (beta, alpha, c, o, other)):
                    return _edit(mol, [(c, o)], name)
            elif _mapped(row, (other, c, o, alpha, beta, *end)):
                return _edit(mol, [(alpha, beta)], name)
        return _INVALID

    if name == "polycarbonyl reduction":
        edits = row.changes.get("bond_order_changes", ())
        if (key != "NaBH4 (excess)" or row.sites or not 2 <= len(sites) <= 4
                or len(edits) != len(sites) or any((c, o, 2, 1) not in edits for c, o in sites)):
            return _INVALID
        return _edit(mol, sites, name)
    if key == "NaBH4 (excess)" and len(sites) != 1:
        return _INVALID
    reagent = "NaBH4" if key == "NaBH4 (excess)" else key
    for (c, o), count in sites.items():
        if count == 1:
            valid = name == f"{reagent} aldehyde reduction" and _mapped(row, (c, o))
        else:
            a, b = [n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != o]
            valid = name == f"{reagent} ketone reduction" and (
                _mapped(row, (a, c, o, b)) or _mapped(row, (b, c, o, a)))
        if valid:
            return _edit(mol, [(c, o)], _DIRECT[key])
    return _INVALID
