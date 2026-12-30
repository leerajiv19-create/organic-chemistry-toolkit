"""Bounded endpoint checks independent of predictor templates, origins and verdicts."""

from collections import Counter

from rdkit import Chem

from ._stereo_analysis import _stereo_sites

# First atom occupies the departing ligand's position in the neighbor list.
_DONORS = {
    "NaOH": "O", "NaOMe": "OC", "NaOEt": "OCC", "NaOPr": "OCCC",
    "KOtBu": "OC(C)(C)C", "NaCN": "C#N", "NaCl": "Cl", "NaSH": "S",
    "NaSMe": "SC", "NaSPh": "Sc1ccccc1", "NaN3": "N=[N+]=[N-]", "NaOAc": "OC(C)=O",
    "NaI": "I", "KI": "I", "NaCCH": "C#C", "NaNH2": "N", "NaBr": "Br",
}
_SURFACE = {
    "alkene deuteration": ("D2/Pd-C", "surface addition", "[C]=[C]"),
    "alkene hydrogenation": ("H2/Pd-C", "hydrogenation", "[C]=[C]"),
    "alkyne complete hydrogenation": ("H2/Pd-C", "hydrogenation", "[C]#[C]"),
    "bromination": ("Br2", "halogenation", "[C]=[C]"),
    "alkene chlorination": ("Cl2", "halogenation", "[C]=[C]"),
    "epoxidation": ("mCPBA", "epoxidation", "[C]=[C]"),
}

# One net conversion, no carbon-carbon connectivity change. No site or mechanism inference.
_NET = {
    "MnO2": {"H": -2}, "Lindlar": {"H": 2}, "Na/NH3": {"H": 2},
    "HCl": {"H": 1, "Cl": 1}, "HBr": {"H": 1, "Br": 1}, "HBr/ROOR": {"H": 1, "Br": 1},
    "BH3": {"H": 2, "O": 1}, "OsO4": {"H": 2, "O": 2},
    "OsO4 then H+": {"H": 2, "O": 2},
    "HNO3/H2SO4": {"H": -1, "N": 1, "O": 2}, "Br2/FeBr3": {"H": -1, "Br": 1},
    "Cl2/FeCl3": {"H": -1, "Cl": 1}, "I2/oxidant": {"H": -1, "I": 1},
    "NaNO2/HCl": {"H": -2, "N": 1, "charge": 1},
    "CuCl": {"N": -2, "Cl": 1, "charge": -1}, "CuBr": {"N": -2, "Br": 1, "charge": -1},
    "KI": {"N": -2, "I": 1, "charge": -1}, "HBF4/heat": {"N": -2, "F": 1, "charge": -1},
    "H3PO2": {"N": -2, "H": 1, "charge": -1},
}


def _inventory(mols):
    atoms, labels = Counter(), Counter()
    charge = 0
    for mol in mols:
        for atom in mol.GetAtoms():
            symbol = atom.GetSymbol()
            atoms[symbol] += 1
            atoms["H"] += atom.GetTotalNumHs()
            if atom.GetIsotope():
                labels[f"{atom.GetIsotope()}{symbol}"] += 1
            charge += atom.GetFormalCharge()
    return atoms, labels, charge


def _delta(start, end):
    return {k: end[k] - start[k] for k in sorted(start.keys() | end.keys()) if start[k] != end[k]}


def _isotope_key(mol):
    """Keep isotope positions (including D) independently of stereo and input order."""
    copy = Chem.Mol(mol)
    Chem.RemoveStereochemistry(copy)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(Chem.RemoveHs(copy))


def _key(mol, carbon_only=False):
    """Canonical connectivity, ignoring maps, isotope and stereo; optionally only C-C adjacency."""
    graph = Chem.RWMol()
    ids = {}
    for atom in mol.GetAtoms():
        if carbon_only and atom.GetAtomicNum() != 6:
            continue
        if not carbon_only and atom.GetAtomicNum() == 1:
            continue
        copy = Chem.Atom(atom.GetAtomicNum())
        if not carbon_only:
            copy.SetFormalCharge(atom.GetFormalCharge())
            copy.SetNumRadicalElectrons(atom.GetNumRadicalElectrons())
        ids[atom.GetIdx()] = graph.AddAtom(copy)
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in ids and j in ids:
            graph.AddBond(ids[i], ids[j], Chem.BondType.SINGLE if carbon_only else bond.GetBondType())
    return Chem.MolToSmiles(graph)


_RING_SUBSTITUENTS = {
    ("HNO3/H2SO4", "aromatic nitration"): "[N+](=O)[O-]",
    ("SO3/H2SO4", "aromatic sulfonation"): "S(=O)(=O)O",
    ("Cl2/FeCl3", "aromatic chlorination"): "Cl",
    ("Br2/FeBr3", "aromatic bromination"): "Br",
    ("I2/oxidant", "aromatic iodination"): "I",
}


def _site(row, number, slot=0):
    source, index = (row.sites or {}).get(number, (None, None))
    return index if source == slot else None


def _replace(graph, center, leaving, fragment):
    donor = Chem.MolFromSmiles(fragment)
    graph.ReplaceAtom(leaving, donor.GetAtomWithIdx(0))
    graph.GetAtomWithIdx(center).InvertChirality()
    indices = [leaving] + [graph.AddAtom(atom) for atom in list(donor.GetAtoms())[1:]]
    for bond in donor.GetBonds():
        graph.AddBond(indices[bond.GetBeginAtomIdx()], indices[bond.GetEndAtomIdx()], bond.GetBondType())


def _anti_enone(mol, graph, center, beta, leaving):
    # Match local chiral arrangements directly, independent of the predictor's
    # permutation counting. References are the alkyl and acyl carbons, not CIP labels.
    for first in ("@", "@@"):
        for second in ("@", "@@"):
            query = Chem.MolFromSmarts(f"[CX4][C{first}H]([Cl,Br,I])[C{second}H]([CX4])C(=O)[CX4]")
            for left, c, x, b, _, right, _, _ in mol.GetSubstructMatches(query, useChirality=True):
                if (c, x, b) != (center, leaving, beta):
                    continue
                bond = graph.GetBondBetweenAtoms(c, b)
                refs = (left, right) if bond.GetBeginAtomIdx() == c else (right, left)
                bond.SetStereoAtoms(*refs)
                bond.SetStereo(Chem.BondStereo.STEREOTRANS if first != second else Chem.BondStereo.STEREOCIS)
                Chem.SetDoubleBondNeighborDirections(graph)
                return


def _fixed_anti_endpoint(mol, row):
    """Read both tetrahedra by chiral substructure matching, not predictor parity."""
    if row.mechanism != "E2" or row.template not in {
            "dehydrohalogenation", "anion beta elimination", "sulfonate elimination"}:
        return None
    b, c = _site(row, 1), _site(row, 2)
    if any(i is None or not 0 <= i < mol.GetNumAtoms() for i in (b, c)):
        return None
    beta, alpha = (mol.GetAtomWithIdx(i) for i in (b, c))
    if (beta.GetTotalNumHs() != 1 or any(a.IsInRing() or not a.GetChiralTag()
                                         for a in (alpha, beta))):
        return None
    leaving = "[O;D2;$([O]S(=O)(=O)[#6])]" if row.template == "sulfonate elimination" else "[Cl,Br,I]"
    if sum(i == c for i, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-" + leaving))) != 1:
        return None
    expanded = Chem.AddHs(mol, onlyOnAtoms=[b, c])
    # Query order: left–alpha(X)(beta)–other; beta(branch)(right)–H.
    # With X opposite H, matching windings put left and right on the same side.
    # Fix beta's query winding: its two non-H branches can exchange query
    # slots. Alpha's left reference must be non-H, so try both windings there.
    for winding, sense in (("@", Chem.BondStereo.STEREOCIS), ("@@", Chem.BondStereo.STEREOTRANS)):
        query = Chem.MolFromSmarts(f"[!#1][C{winding}]({leaving})([C@]([!#1])([!#1])[#1])[*]")
        for left, center, x, neighbor, _, right, _, _ in expanded.GetSubstructMatches(
                query, useChirality=True, uniquify=False):
            if (center, neighbor) != (c, b):
                continue
            graph = Chem.RWMol(mol)
            graph.RemoveBond(c, x)
            for i in (c, b):
                atom = graph.GetAtomWithIdx(i)
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                atom.SetNoImplicit(False)
                atom.SetNumExplicitHs(0)
            bond = graph.GetBondBetweenAtoms(c, b)
            bond.SetBondType(Chem.BondType.DOUBLE)
            bond.SetStereoAtoms(*((left, right) if bond.GetBeginAtomIdx() == c else (right, left)))
            bond.SetStereo(sense)
            Chem.SetDoubleBondNeighborDirections(graph)
            ids = []
            parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=ids)
            product = next(part for part, indices in zip(parts, ids) if c in indices)
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
            return product
    return None


def _acyl_transfer(row, inputs, key):
    """Rebuild the main alcohol with two copies of the donor, or two implicit H."""
    hydride = key == "LiAlH4"
    mechanism = "hydride reduction" if hydride else "acyl substitution then Grignard addition"
    invalid = None, mechanism, "Incorrect acyl site, reagent or carbon donor."
    if (hydride != row.template.startswith("LiAlH4") or key not in {"LiAlH4", "Grignard"}
            or len(inputs) != (1 if hydride else 2)):
        return invalid
    graph = Chem.RWMol(inputs[0])
    group = "Cl" if "acid chloride" in row.template else "[OX2]-[#6]"
    sites = tuple(_site(row, i) for i in (1, 2, 3))
    matches = graph.GetSubstructMatches(Chem.MolFromSmarts("[#6]-[CX3](=O)!@" + group))
    hit = next((m for m in matches if m[:3] == sites), None)
    if not hit:
        return invalid
    _, carbon, oxygen, leaving = hit[:4]
    graph.RemoveBond(carbon, leaving)
    graph.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.SINGLE)
    if not hydride:
        donors = inputs[1].GetSubstructMatches(Chem.MolFromSmarts("[#6]-[Mg]-[Cl,Br,I]"))
        if len(donors) != 1 or donors[0][0] != _site(row, 4, 1):
            return invalid
        donor, mg, _ = donors[0]
        for _ in range(2):
            offset = graph.GetNumAtoms()
            graph.InsertMol(inputs[1])
            graph.RemoveBond(offset + donor, offset + mg)
            graph.AddBond(carbon, offset + donor, Chem.BondType.SINGLE)
    # Select by atom origin, not size: an ester may release a larger alcohol.
    ids = []
    parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=ids, sanitizeFrags=False)
    product = next(m for m, indices in zip(parts, ids) if carbon in indices)
    if Chem.SanitizeMol(product, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return invalid
    return product, mechanism, "Acyl-derived alcohol only; workup fragments checked during arrow replay."


def _anti_dihalides(m, key):
    """Enumerate anti outcomes in local (outer C, partner, X, H) order."""
    if (key not in {"Cl2", "Br2"} or len(Chem.GetMolFrags(m)) != 1
            or m.GetRingInfo().NumRings() or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in {6, 9, 17, 35} or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return None
    multiple = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
    if len(multiple) != 1:
        return None
    bond, = multiple
    stereo = bond.GetStereo()
    if stereo not in {Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ}:
        return None
    ends = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    g = Chem.RWMol(m)
    g.GetBondWithIdx(bond.GetIdx()).SetStereo(Chem.BondStereo.STEREONONE)
    g.GetBondWithIdx(bond.GetIdx()).SetBondType(Chem.BondType.SINGLE)
    for b in g.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    for side, i in enumerate(ends):
        atom = m.GetAtomWithIdx(i)
        if atom.GetTotalNumHs() != 1 or any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
            return None
        g.AddBond(i, g.AddAtom(Chem.Atom(17 if key == "Cl2" else 35)), Chem.BondType.SINGLE)
        # Anti delivery gives opposite local hands for E, equal for Z.
        flip = atom.GetNeighbors()[0].GetIdx() in ends
        flip ^= bool(side and stereo == Chem.BondStereo.STEREOE)
        g.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[1 + int(flip)])
    Chem.SanitizeMol(g)
    products = {Chem.MolToSmiles(g)}
    for i in ends:
        g.GetAtomWithIdx(i).InvertChirality()
    products.add(Chem.MolToSmiles(g))
    return set(ends), products


def _cyclic_halohydrin(m, row, key):
    """Require opposite ring faces without using the predictor's alkene face rules."""
    from .chmc42 import _ring_face
    i, j = _site(row, 1), _site(row, 2)
    invalid = None, "halohydrin", "Expected anti water capture across the reported ring alkene."
    if i is None or j is None or i == j:
        return invalid
    rings = [r for r in m.GetRingInfo().AtomRings() if i in r and j in r]
    if len(rings) != 1 or not 4 <= len(rings[0]) <= 7:
        return None
    g = Chem.RWMol(m)
    bond = g.GetBondBetweenAtoms(i, j)
    if not bond or bond.GetBondType() != Chem.BondType.DOUBLE:
        return invalid
    bond.SetBondType(Chem.BondType.SINGLE)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    o = g.AddAtom(Chem.Atom(8))
    x = g.AddAtom(Chem.Atom(35 if key == "Br2" else 17))
    g.AddBond(i, o, Chem.BondType.SINGLE)
    g.AddBond(j, x, Chem.BondType.SINGLE)
    Chem.SanitizeMol(g)
    for a in (1, 2):
        for b in (1, 2):
            g.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[a])
            g.GetAtomWithIdx(j).SetChiralTag(Chem.ChiralType.values[b])
            if _ring_face(g, rings[0], i, o) == _ring_face(g, rings[0], j, x):
                continue
            if row.products == (Chem.MolToSmiles(g),):
                return g, "halohydrin", "O and halogen on opposite ring faces; remote configurations retained."
    return invalid


def _ether_endpoint(m, key, row):
    """Audit net connectivity via a mapped reaction independent of the polar search."""
    from rdkit.Chem import rdChemReactions

    invalid = None, "polar addition", "Incorrect alkene, migration, alcohol capture or shuttle inventory."
    chain = "C" if key == "MeOH/H+" else "CC"
    acid = chain + "[OH2+]"
    size = len(row.sites)
    if (size not in (2, 3, 4) or set(row.sites) != set(range(1, size + 1))
            or row.template != "alkene alcohol capture" or len(row.products) != 1
            or row.changes.get("net_inputs") != acid + "." + chain + "O"
            or row.changes.get("coproducts") != (acid,)):
        return invalid
    # A terminal primary cation is outside the capture model except for
    # ethene. Check before rebuilding the final, uncharged ether.
    i, j = (_site(row, n) for n in (1, 2))
    if (not all(0 <= n < m.GetNumAtoms() for n in (i, j))
            or (m.GetAtomWithIdx(j).GetDegree() == 1 and m.GetAtomWithIdx(i).GetDegree() > 1)):
        return invalid
    source, target = {
        2: ("[C:1]=[C:2]", "[C:1]-[C:2]O"),
        3: ("[C:1]=[C:2]-[CX4;!H0:3]", "[C:1]-[C:2]-[C:3]O"),
        4: ("[C:1]=[C:2]-[CX4:3]-[CX4:4]", "[C:1]-[C:2]([C:4])-[C:3]O"),
    }[size]
    reaction = rdChemReactions.ReactionFromSmarts(source + ">>" + target + chain)
    for candidate, in reaction.RunReactants((m,)):
        indices = {a.GetIntProp("old_mapno"): (0, a.GetIntProp("react_atom_idx"))
                   for a in candidate.GetAtoms() if a.HasProp("old_mapno")}
        if indices != row.sites:
            continue
        for atom in candidate.GetAtoms():
            if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") <= 3:
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        Chem.SanitizeMol(candidate)
        return candidate, "polar addition", "Checked alcohol connectivity and remote stereo; capture face unresolved."
    return invalid


def _pair_endpoint(row, inputs, solvent=""):
    """Rebuild an explicit anion reaction with H-expanded electron transfers."""
    from ._discovery import _apply
    from ._pair_paths import _ALCOHOLS, _ATTACK, _LOSS

    mechanism = {_ATTACK: "SN2", _LOSS: "E2"}.get(row.template)
    invalid = None, mechanism, "Expected one alkyl halide and one compatible anion at the indicated sites."
    if len(inputs) != 2 or not mechanism:
        return invalid
    substrate, partner = inputs
    sites = substrate.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[Cl,Br,I]"))
    donors = partner.GetSubstructMatches(Chem.MolFromSmarts("[O-,S-;D1]-[CX4]"))
    if len(sites) != 1 or len(donors) != 1:
        return invalid
    c, x = sites[0]
    d = substrate.GetNumAtoms() + donors[0][0]
    mixture = Chem.CombineMols(substrate, partner)
    alcohol = _ALCOHOLS.get(solvent.casefold())
    swap = row.changes.get("alcohol_exchange")
    if alcohol:
        if (type(swap) is not bool or row.changes.get("net_inputs") != alcohol
                or Chem.MolToSmiles(partner, isomericSmiles=False) not in {"C[O-]", "CC[O-]"}):
            return invalid
        medium = Chem.MolFromSmiles(alcohol)
        o, = [a.GetIdx() for a in medium.GetAtoms() if a.GetAtomicNum() == 8]
        source = (2, o) if swap else (1, donors[0][0])
        if row.changes.get("active_oxygen") != source:
            return invalid
        other = mixture.GetNumAtoms() + o
        mixture = Chem.CombineMols(mixture, medium)
    elif swap is not None:
        return invalid
    state = Chem.AddHs(mixture)
    if swap:
        h = next(a.GetIdx() for a in state.GetAtomWithIdx(other).GetNeighbors() if a.GetAtomicNum() == 1)
        state = _apply(state, "proton transfer", [(d, (d, h)), ((other, h), other)])
        d = other
    if mechanism == "SN2":
        if _site(row, 1) != c or state.GetAtomWithIdx(c).GetTotalNumHs(includeNeighbors=True) == 0:
            return invalid
        kind, moves = "substitution", [(d, (d, c)), ((c, x), x)]
    else:
        b = _site(row, 1)
        if (_site(row, 2) != c or b not in [a.GetIdx() for a in substrate.GetAtomWithIdx(c).GetNeighbors()
                                          if a.GetAtomicNum() == 6]
                or state.GetAtomWithIdx(d).GetAtomicNum() != 8):
            return invalid
        h = next((a.GetIdx() for a in state.GetAtomWithIdx(b).GetNeighbors() if a.GetAtomicNum() == 1), None)
        if h is None:
            return invalid
        kind, moves = "E2", [(d, (d, h)), ((b, h), (b, c)), ((c, x), x)]
    result = Chem.RemoveHs(_apply(state, kind, moves))
    indices = []
    parts = Chem.GetMolFrags(result, asMols=True, fragsMolAtomMapping=indices)
    main = next(i for i, ids in enumerate(indices) if c in ids)
    extras = sorted(Chem.MolToSmiles(part) for i, part in enumerate(parts) if i != main)
    if row.changes.get("net_inputs") != (alcohol or "") or sorted(row.changes.get("coproducts", ())) != extras:
        return None, mechanism, "Halide or conjugate alcohol disagrees with the explicit anion transfer."
    if alcohol:
        # Check even indistinguishable methyl groups against their actual input slots.
        sources = ((slot, i) for slot, part in enumerate((substrate, partner, medium))
                   for i in range(part.GetNumAtoms()))
        labels = {source: j for j, source in enumerate(sources, 1)}
        expected = Chem.Mol(result)
        for atom in expected.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        observed = Chem.MolFromSmiles(".".join((*row.products, *row.changes["coproducts"])))
        maps = [row.changes.get("product_origins", ()), *row.changes.get("coproduct_origins", ())]
        if [len(m) for m in maps] != [len(ids) for ids in Chem.GetMolFrags(observed)]:
            return invalid
        for atom, source in zip(observed.GetAtoms(), (s for mapping in maps for s in mapping)):
            atom.SetAtomMapNum(labels.get(tuple(source), 0))
        for graph in (expected, observed):
            Chem.RemoveStereochemistry(graph)
        if Chem.MolToSmiles(expected) != Chem.MolToSmiles(observed):
            return None, mechanism, "Product atom origins disagree with the active alkoxide."
    return parts[main], mechanism, "Checked explicit donor, halide departure and coproducts by electron transfer."


def _expect(row, inputs, key, solvent=""):
    """Return an expected endpoint, mechanism label and scope; None means outside scope."""
    from . import _acid_endpoints, _carbon_substitution, _condition_products, _cyanide_stages
    from . import _aryne, _iminium_closure, _internal_capture, _ionic_carbon, _nitrogen_stages, _proton_sites
    from ._advanced_families import _S_OXYGENS, _SULFOXIDE, _FURTHER_OXIDATION
    if key == "alkoxide or thiolate":
        target, mechanism, note = _pair_endpoint(row, inputs, solvent)
        if target is not None and (anti := _fixed_anti_endpoint(inputs[0], row)) is not None:
            if _isotope_key(anti) != _isotope_key(target):
                return None, mechanism, "Anti elimination and electron transfer give different endpoints."
            return anti, mechanism, note + " Checked fixed anti geometry independently."
        return target, mechanism, note
    if key in {"NaOMe", "NaOEt", "NaOPr", "NaOH", "KOtBu", "NaOtBu"}:
        anti = _fixed_anti_endpoint(inputs[0], row)
        if anti is not None:
            return anti, "E2", "Checked fixed anti geometry and retained configurations independently."
    if row.template in _S_OXYGENS:
        mechanism = "sulfur oxidation"
        graph = Chem.RWMol(inputs[0])
        site = _site(row, 1)
        if site is None or not 0 <= site < graph.GetNumAtoms():
            return None, mechanism, "Missing sulfur site."
        atom = graph.GetAtomWithIdx(site)
        attached = sorted(n.GetAtomicNum() for n in atom.GetNeighbors())
        expected = [6, 6, 8] if row.template == _FURTHER_OXIDATION else [6, 6]
        if (key not in {"Jones", "mCPBA", "PCC"} or (key == "PCC" and row.template != _SULFOXIDE)
                or atom.GetAtomicNum() != 16 or atom.GetIsAromatic() or atom.GetFormalCharge()
                or attached != expected):
            return None, mechanism, "Expected a carbon-bound sulfide or sulfoxide at the indicated site."
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for _ in range(_S_OXYGENS[row.template]):
            graph.AddBond(site, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        Chem.SanitizeMol(graph)
        return graph, mechanism, "Net oxygen addition at sulfur with both carbon bonds retained."
    if (key, row.template) in {("Br2", "bromination"), ("Cl2", "alkene chlorination")}:
        if anti := _anti_dihalides(inputs[0], key):
            ends, products = anti
            if {_site(row, 1), _site(row, 2)} != ends or len(row.products) != 1 or row.products[0] not in products:
                return None, "halogenation", "Wrong alkene site, anti relationship or remote configuration."
            return Chem.MolFromSmiles(row.products[0]), "halogenation", "Anti addition with retained remote geometry."
    if (key, row.template) in {("Br2", "alkene bromohydrin formation"),
                               ("Cl2", "alkene chlorohydrin formation")}:
        return _cyclic_halohydrin(inputs[0], row, key)
    if key in {"MeOH/H+", "EtOH/H+"} and "ether_capture" in row.changes:
        return _ether_endpoint(inputs[0], key, row)
    if key == "carbocation rearrangement":
        from ._polar_prediction import _shift_endpoint
        return _shift_endpoint(inputs[0], row)
    if key == "ordered magnesium transfer":
        from ._metal_sequence import _endpoint
        return _endpoint(inputs[0], row)
    if key == "LDA (1 equiv)":
        from ._ester_enolate import _endpoint
        return _endpoint(inputs[0], row)
    if key == "Excess H2O, catalytic H+":
        from ._ketal_cleavage import _endpoint
        return _endpoint(inputs[0], row)
    if key == "primary amine/H+" and len(inputs) == 2:
        from ._imine_flow import _endpoint
        return _endpoint(*inputs, row)
    from . import _carbonyl_donors, _diester_closure, _enamine_acylation
    if key == _enamine_acylation._KEY and len(inputs) == 2:
        return _enamine_acylation._endpoint(*inputs, row)
    if key in _carbonyl_donors._KEYS:
        return _carbonyl_donors._endpoint(inputs[0], inputs[1] if len(inputs) == 2 else None, row, key)
    if key == _diester_closure._KEY:
        return _diester_closure._endpoint(inputs[0], row)
    if key in {"imidic acid tautomerization", "enol tautomerization"}:
        from ._carbonyl_tautomer import _endpoint
        return _endpoint(inputs[0], row, key)
    if key == "aluminate collapse":
        from ._aluminate_event import _endpoint
        return _endpoint(inputs[0], row)
    if key == "TsOH (cat)" and row.template.endswith("cyclic hemiacetal formation"):
        m = inputs[0]
        c, o, oh = (_site(row, i) for i in (1, 2, 3))
        kind = "cyclic hemiacetal formation"
        invalid = None, kind, "Incorrect aldehyde, ring closure or retained configuration."
        if ((c, o) not in m.GetSubstructMatches(Chem.MolFromSmarts("[CH]=O"))
                or (oh,) not in m.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))):
            return invalid
        size = len(Chem.GetShortestPath(m, c, oh))
        if size not in (5, 6) or row.template != f"{size}-membered {kind}":
            return invalid
        graph = Chem.RWMol(m)
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
        graph.AddBond(c, oh, Chem.BondType.SINGLE)
        for idx, h in ((o, 1), (oh, 0)):
            graph.GetAtomWithIdx(idx).SetNumExplicitHs(h)
            graph.GetAtomWithIdx(idx).SetNoImplicit(True)
        Chem.SanitizeMol(graph)
        for tag in (Chem.ChiralType.CHI_UNSPECIFIED, Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            graph.GetAtomWithIdx(c).SetChiralTag(tag)
            if (Chem.MolToSmiles(graph),) == row.products:
                return graph, kind, "Reconstructed cyclic hemiacetal; either carbonyl face is possible."
        return invalid
    if "ionic_event" in row.changes:
        from ._ionic_event import _endpoint
        return _endpoint(inputs[0], row, key)
    if "solvent_substitution" in row.changes:
        from ._substitution_sites import _endpoint
        return _endpoint(inputs[0], row, key)
    if key == "NaOMe/MeOH then neutralize":
        from ._diene_exchange import _endpoint
        return _endpoint(inputs[0], row)
    if key == "NBS/hv" and "radical_capture" in row.changes:
        from ._radical_capture import _endpoint
        return _endpoint(inputs[0], row)
    if key == "AlCl3":
        from ._tethered_acylation import _endpoint
        return _endpoint(inputs[0], row)
    if key == "OsO4 then H+" and "diol_trap" in row.changes:
        from ._diol_trap import _endpoint
        return _endpoint(inputs[0], row, key)
    if key in _iminium_closure._KEYS:
        return _iminium_closure._endpoint(inputs[0], row, key)
    if key == "H2O/H+" and "dual_hydrolysis" in row.changes:
        from ._dual_hydrolysis import _endpoint
        return _endpoint(inputs[0], row)
    if key in _aryne._KEYS:
        return _aryne._endpoint(inputs[0], row, key)
    if key in _ionic_carbon._KEYS:
        return _ionic_carbon._endpoint(inputs[0], row, key)
    if key in _cyanide_stages._KEYS:
        return _cyanide_stages._endpoint(inputs[0], row, key)
    if key == "NH2NH2/KOH/heat" and "hot_elimination" in row.changes:
        from ._base_paths import _hot_endpoint
        return _hot_endpoint(inputs[0], row)
    if key == "mCPBA then aqueous hydroxide":
        from ._epoxy_sequence import _endpoint
        return _endpoint(inputs[0], row)
    if key == "HgSO4/H2SO4/H2O":
        from ._mercury_flow import _sulfate_endpoint
        return _sulfate_endpoint(inputs[0], row)
    if key in {"H2SO4 (site-selective dehydration)", "H2SO4/heat", "H3PO4/heat"}:
        from ._dehydration_sites import _endpoint
        return _endpoint(inputs[0], row)
    if key == "cyclic imine (catalytic acid)":
        from ._imine_ring import _endpoint
        return _endpoint(inputs[0], row)
    if "role_plan" in row.changes:
        from ._role_review import _endpoint
        return _endpoint(inputs[0], row)
    if (key == "secondary amine/H+" and row.template == "enamine formation"
            and len(inputs) == 2 and "net_inputs" in row.changes):
        # Independently construct the neutral enamine; do not choose an E/Z geometry.
        carbonyl, amine = inputs
        alpha, carbon = _site(row, 1), _site(row, 2)
        nitrogen = _site(row, 4, 1)
        oxygens = [o for a, c, o in carbonyl.GetSubstructMatches(
            Chem.MolFromSmarts("[CX4;!H0]-[CX3]=O"), uniquify=False) if (a, c) == (alpha, carbon)]
        if (len(oxygens) != 1 or (nitrogen,) not in amine.GetSubstructMatches(
                Chem.MolFromSmarts("[NH;D2;+0]")) or row.changes["net_inputs"] != "[OH3+]"
                or row.changes.get("coproducts") != ("O", "[OH3+]")):
            return None, row.template, "Check alpha hydrogen, amine and acid regeneration."
        graph = Chem.RWMol(Chem.CombineMols(carbonyl, amine))
        n = carbonyl.GetNumAtoms() + nitrogen
        graph.GetBondBetweenAtoms(alpha, carbon).SetBondType(Chem.BondType.DOUBLE)
        graph.GetAtomWithIdx(alpha).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        graph.AddBond(carbon, n, Chem.BondType.SINGLE)
        for i in (alpha, n):
            graph.GetAtomWithIdx(i).SetNumExplicitHs(0)
            graph.GetAtomWithIdx(i).SetNoImplicit(False)
        graph.RemoveAtom(oxygens[0])
        if Chem.SanitizeMol(graph, catchErrors=True):
            return None, row.template, "Invalid enamine valence."
        return graph, row.template, "Checked alpha C=C formation and C–N capture; no E/Z preference."
    if ("terminal_opening" in row.changes or
            (key in {"MeOH/H+", "EtOH/H+", "H2O/H+"} and "acid_epoxide" in row.changes)):
        from rdkit.Chem import rdChemReactions

        mechanism = "acidic epoxide opening"
        substrate = inputs[0]
        if key == "H2O/H+" and "acid_epoxide" in row.changes:
            incoming, mechanism = "O", "epoxide hydrolysis"
            site = row.changes["acid_epoxide"]
            if "meso_face" in row.changes:
                from ._acid_epoxide import _meso_source
                substrate = _meso_source(substrate, site, row.changes["meso_face"])
        elif "terminal_opening" in row.changes:
            site = row.changes["terminal_opening"]
            incoming = {"NaOEt": "OCC", "H2O/H+": "O", "HCl": "Cl", "HBr": "Br"}.get(key)
            aqueous = solvent.lower().strip() in {"water", "aqueous", "h2o"}
            if aqueous and key in {"HCl", "HBr"} and row.template == "epoxide hydrolysis":
                incoming = "O"
            if key == "NaOEt":
                mechanism = "epoxide opening"
            rings = inputs[0].GetSubstructMatches(Chem.MolFromSmarts("[CH2]1[CX4][O]1"), uniquify=False)
            if (not incoming or incoming != row.changes["incoming"] or
                    not any(site == (a, b, o) or (key != "NaOEt" and site == (b, a, o))
                            for a, b, o in rings)):
                return None, mechanism, "Unexpected donor or attack site for this epoxide."
        else:
            incoming = "OC" if key == "MeOH/H+" else "OCC"
            site = row.changes["acid_epoxide"]
        # Explicit donor replacement at the same ligand slot. The ring
        # digit precedes C2, just as the incoming alkoxy branch does.
        rx = rdChemReactions.ReactionFromSmarts(
            f"[C@:1]1[C:2][O:3]1>>[C@:1]({incoming})[C:2][OH:3]")
        for (product,) in rx.RunReactants((substrate,)):
            sites = {a.GetIntProp("old_mapno"): (0, a.GetIntProp("react_atom_idx"))
                     for a in product.GetAtoms() if a.HasProp("old_mapno")}
            if sites == row.sites and tuple(sites[n][1] for n in (1, 2, 3)) == site:
                Chem.SanitizeMol(product)
                Chem.AssignStereochemistry(product, cleanIt=True, force=True)
                return product, mechanism, "Checked backside opening and retained C–O."
        return None, "", "Inconsistent epoxide attack site."
    if key in _internal_capture._KEYS:
        return _internal_capture._endpoint(inputs[0], row, key)
    if key in _nitrogen_stages._KEYS:
        return _nitrogen_stages._endpoint(inputs[0], row, key)
    if key in _proton_sites._KEYS:
        return _proton_sites._endpoint(inputs[0], row, key)
    if key in _acid_endpoints._KEYS:
        return _acid_endpoints._endpoint(inputs[0], row, key)
    if key in _carbon_substitution._KEYS:
        return _carbon_substitution._endpoint(inputs[0], inputs[1], row, key)
    if key in _condition_products._KEYS:
        return _condition_products._endpoint(inputs[0], row, key)
    if key == "pinacol rearrangement":
        from ._diol_migration import _endpoint
        return _endpoint(inputs[0], row)
    if key == "H2O2 then heat":
        from ._cope_elimination import _endpoint
        return _endpoint(inputs[0], row)
    if key in {"Br2/heat (pyridine ring)", "dienone-phenol rearrangement"}:
        from ._ring_conditions import _endpoint
        return _endpoint(inputs[0], row, key)
    if key == "NaH then alkyl halide":
        from ._williamson import _endpoint
        return _endpoint(*inputs, row)
    if key == "H2CrO4 (excess)":
        from ._chromic_oxidation import _endpoint
        return _endpoint(inputs[0], row)
    if key == "quaternary ammonium hydroxide, heat":
        from ._onium_elimination import _endpoint
        return _endpoint(inputs[0], row)
    if row.template in {"LiAlH4 acid chloride reduction", "acid chloride Grignard acyl substitution",
                        "ester Grignard acyl substitution"}:
        return _acyl_transfer(row, inputs, key)
    if "metathesis" in row.changes:
        from ._metathesis import _endpoint
        return _endpoint(row, inputs[0], key)
    if "metal_addition" in row.changes:
        from ._metal_additions import _endpoint
        return _endpoint(row, inputs, key)
    from . import _aryl_sequence, _base_equilibria, _condensation_partners, _exhaustive_hydride
    from . import _anion_closure, _carbonyl_roles, _ketal_workup, _organometal_stages, _thermal_roles
    if key == _anion_closure._KEY:
        return _anion_closure._endpoint(inputs[0], row)
    if key == _ketal_workup._KEY:
        return _ketal_workup._endpoint(inputs[0], inputs[1] if len(inputs) == 2 else None, row)
    if key in _thermal_roles._KEYS and len(inputs) == 1:
        return _thermal_roles._endpoint(inputs[0], row, key)
    if key in _carbonyl_roles._KEYS:
        return _carbonyl_roles._endpoint(inputs[0], inputs[1] if len(inputs) == 2 else None, row, key)
    from . import _carbon_transfer, _ylide_transfer
    if key == _ylide_transfer._STAGED and len(inputs) == 2:
        return _ylide_transfer._staged_endpoint(*inputs, row)
    if key == _ylide_transfer._KEY and len(inputs) == 2:
        return _ylide_transfer._endpoint(*inputs, row)
    if key == _carbon_transfer._KEY and len(inputs) == 2:
        return _carbon_transfer._endpoint(*inputs, row)
    if key == _carbon_transfer._PREPARE:
        return _carbon_transfer._prepared_endpoint(inputs[0], row)
    if key in _organometal_stages._NAMES and len(inputs) == 2:
        return _organometal_stages._endpoint(*inputs, row, key)
    if key == _aryl_sequence._KEY:
        return _aryl_sequence._endpoint(inputs[0], row)
    if key in _condensation_partners._NAMES and len(inputs) == 2:
        return _condensation_partners._endpoint(*inputs, row, key)
    if key == _exhaustive_hydride._KEY:
        return _exhaustive_hydride._endpoint(inputs[0], row, key)
    if key in _base_equilibria._KEYS:
        return _base_equilibria._endpoint(inputs[0], row, key)
    if key == "Pd(0), Et3N (Heck)" and len(inputs) == 2:
        from ._heck import _endpoint
        return _endpoint(*inputs, row)
    if key == "nitrile oxide [3+2]" and len(inputs) == 2:
        from ._dipolar_capture import _endpoint
        return _endpoint(*inputs, row)
    if key == "nitrone [3+2]" and len(inputs) == 2:
        from ._nitrone import _endpoint
        return _endpoint(*inputs, row)
    if key == "Diels-Alder" and len(inputs) == 2:
        diene, partner = inputs
        chain = tuple(_site(row, i) for i in range(1, 5))
        pair = tuple(_site(row, i, 1) for i in (5, 6))
        if (chain not in diene.GetSubstructMatches(Chem.MolFromSmarts("C=C-C=C"), uniquify=False)
                or pair not in partner.GetSubstructMatches(Chem.MolFromSmarts("C=,#C"), uniquify=False)):
            return None, "", "Expected a conjugated diene and a distinct carbon π bond."
        graph = Chem.RWMol(Chem.CombineMols(diene, partner))
        a, b, c, d = chain
        e, f = (diene.GetNumAtoms() + i for i in pair)
        for i, j in ((a, b), (c, d), (e, f)):
            bond = graph.GetBondBetweenAtoms(i, j)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondType(Chem.BondType.DOUBLE if bond.GetBondType() == Chem.BondType.TRIPLE
                             else Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.DOUBLE)
        graph.AddBond(d, e, Chem.BondType.SINGLE)
        graph.AddBond(f, a, Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        return graph, "Diels-Alder", "Checked six-center connectivity only, not approach geometry."
    if "alcohol_shift" in row.changes:
        from ._alcohol_shift import _endpoint
        return _endpoint(row, inputs[0], key)
    if "tertiary_capture" in row.changes:
        from ._tertiary_capture import _endpoint
        return _endpoint(row, inputs[0], key)
    if "vinyl_bromide" in row.changes:
        from ._alkyne_addition import _hbr_endpoint
        return _hbr_endpoint(row, inputs[0], key)
    if "alkyne_path" in row.changes:
        from ._alkyne_addition import _endpoint
        return _endpoint(row, inputs[0], key)
    if "grignard_scope" in row.changes:
        invalid = None, "", "Incorrect RMgX carbon, N–H site or carbonate carbonyl."
        if len(inputs) != 2 or key != "Grignard":
            return invalid
        substrate, donor = inputs
        match = donor.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[Mg]-[Br,Cl,I]"))
        if not match or _site(row, 2, 1) != match[0]:
            return invalid
        r, mg, _ = match
        center = _site(row, 1)
        amide = row.template == "amide N-H Grignard quench"
        if amide:
            if not any(n == center for n, _, _ in substrate.GetSubstructMatches(
                    Chem.MolFromSmarts("[NH,NH2]-C=O"))):
                return invalid
            graph = Chem.RWMol(substrate)
        else:
            site = substrate.GetSubstructMatch(Chem.MolFromSmarts("[OX2]-C(=O)-[OX2]"))
            if not site or site[1] != center or row.template != "carbonate Grignard addition":
                return invalid
            graph = Chem.RWMol(substrate)
            graph.RemoveBond(center, site[0])
            graph.RemoveBond(center, site[3])
            graph.GetBondBetweenAtoms(center, site[2]).SetBondType(Chem.BondType.SINGLE)
            graph.GetAtomWithIdx(site[2]).SetNoImplicit(False)
        for _ in range(1 if amide else 3):
            offset = graph.GetNumAtoms()
            graph.InsertMol(donor)
            graph.RemoveBond(offset + r, offset + mg)
            if amide:
                graph.GetAtomWithIdx(offset + r).SetNumExplicitHs(0)
                graph.GetAtomWithIdx(offset + r).SetNoImplicit(False)
            else:
                graph.AddBond(center, offset + r, Chem.BondType.SINGLE)
        keep = [i for part in Chem.GetMolFrags(graph) if center in part or offset + r in part for i in part]
        graph.UpdatePropertyCache()
        target = Chem.MolFromSmiles(Chem.MolFragmentToSmiles(graph, atomsToUse=keep))
        return (target, "proton transfer" if amide else "successive acyl substitution and addition",
                "Checked recovered amide plus RH." if amide else "Checked three carbon groups on the former carbonate carbon.")
    if "ether_site" in row.changes:
        graph = Chem.RWMol(inputs[0])
        c, o = _site(row, 1), _site(row, 2)
        if (c, o) not in graph.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[O;D2;!R]")):
            return None, "", "Cleavage requires an alkyl C–O bond."
        if key in {"HBr", "HI"} and graph.GetAtomWithIdx(c).GetTotalNumHs() == 1:
            # Keep the old oxygen's position in the ligand order, then
            # restore the phenol oxygen on the detached aryl fragment.
            aryl = next(a for a in graph.GetAtomWithIdx(o).GetNeighbors() if a.GetIdx() != c)
            if not aryl.GetIsAromatic() or row.changes["ether_site"] != (o, c, None):
                return None, "", "Expected an aryl ether and the secondary alkyl site."
            i = aryl.GetIdx()
            graph.RemoveBond(o, i)
            _replace(graph, c, o, key[1:])
            graph.AddBond(i, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            return graph, "SN2", "Checked phenol formation and inversion for the direct displacement path."
        graph.RemoveBond(c, o)
        graph.GetAtomWithIdx(o).SetNoImplicit(False)
        tertiary = graph.GetAtomWithIdx(c).GetDegree() == 3
        if key == "TFA" and tertiary:
            beta = row.changes["ether_site"][2]
            graph.GetBondBetweenAtoms(c, beta).SetBondType(Chem.BondType.DOUBLE)
            mechanism = "E1"
        elif key in {"HBr", "HI"}:
            graph.AddBond(c, graph.AddAtom(Chem.Atom(key[1:])), Chem.BondType.SINGLE)
            mechanism = "SN1" if tertiary else "SN2"
        else:
            return None, "", "Unsupported ether cleavage."
        Chem.SanitizeMol(graph)
        return graph, mechanism, "Checked the alkyl C–O cleavage and both product fragments."
    if "enone_site" in row.changes:
        invalid = None, "", "Expected the donor at the beta carbon of a supported conjugated carbonyl."
        if len(inputs) != 2 or key not in {"Gilman then H3O+", "aza-Michael"}:
            return invalid
        mol, donor = inputs
        beta, alpha, c, o = (_site(row, i) for i in range(1, 5))
        index = _site(row, 5, 1)
        if ((beta, alpha, c, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C-C=O"))
                or index is None or not 0 <= index < donor.GetNumAtoms()):
            return invalid
        if not any(a.GetAtomicNum() == 6 and a.GetIdx() != alpha
                   for a in mol.GetAtomWithIdx(c).GetNeighbors()):
            ester = Chem.MolFromSmarts("[CH2]=[CH]C(=O)O[CX4]")
            if (key != "aza-Michael" or not any(hit[:4] == (beta, alpha, c, o)
                                               for hit in mol.GetSubstructMatches(ester))
                    or donor.GetAtomWithIdx(index).GetTotalNumHs() != 1):
                return invalid
        graph = Chem.RWMol(Chem.CombineMols(mol, donor))
        bond = graph.GetBondBetweenAtoms(beta, alpha)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondType(Chem.BondType.SINGLE)
        graph.GetAtomWithIdx(alpha).SetNoImplicit(False)
        incoming = mol.GetNumAtoms() + index
        atom = graph.GetAtomWithIdx(incoming)
        if key == "Gilman then H3O+":
            copper = [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() == 29]
            if atom.GetAtomicNum() != 6 or len(copper) != 1:
                return invalid
            graph.RemoveBond(incoming, copper[0])
        elif atom.GetAtomicNum() != 7 or not atom.GetTotalNumHs():
            return invalid
        else:
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        graph.AddBond(beta, incoming, Chem.BondType.SINGLE)
        target = Chem.GetMolFrags(graph, asMols=True)[0]
        if row.changes.get("acetal_workup"):
            matches = target.GetSubstructMatches(Chem.MolFromSmarts("c-[CH]1O[CH2][CH2]O1"))
            if key != "Gilman then H3O+" or len(matches) != 1 or "OCCO" not in row.changes["coproducts"]:
                return invalid
            _, center, *ring = matches[0]
            opened = Chem.RWMol(target)
            opened.AddBond(center, opened.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
            for i in sorted(ring, reverse=True):
                opened.RemoveAtom(i)
            Chem.SanitizeMol(opened)
            return opened, "conjugate addition", "Verified beta attachment and subsequent acetal hydrolysis."
        return target, "conjugate addition", "Verified beta attachment, retained carbonyl and remote bonds."
    if "vinyl_elimination" in row.changes:
        graph = Chem.RWMol(inputs[0])
        beta, alpha, x = (_site(row, i) for i in (1, 2, 3))
        if (key not in {"NaNH2", "NaNH2 then H3O+", "2 equiv NaNH2 then H3O+"}
                or (beta, alpha, x) not in graph.GetSubstructMatches(
                Chem.MolFromSmarts("[CX3;!H0]=!@[CX3]-[Cl,Br,I]"))):
            return None, "", "Expected a vinylic halide and adjacent hydrogen."
        graph.RemoveBond(beta, alpha)
        graph.AddBond(beta, alpha, Chem.BondType.TRIPLE)
        graph.GetAtomWithIdx(beta).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(beta).SetNoImplicit(False)
        graph.RemoveAtom(x)
        Chem.SanitizeMol(graph)
        return graph, "vinylic elimination", "Net loss of HX; no rate or stereochemical preference inferred."
    if key == "Na2CO3":
        from ._halohydrin import _endpoint
        return _endpoint(inputs[0], row)
    if "carbonate_ethylation" in row.changes:
        graph = Chem.RWMol(inputs[0])
        acid, phenol, attack = sites = tuple(_site(row, i) for i in (1, 2, 3))
        if (key != "2 Na2CO3 then EtBr then H3O+" or len(inputs) != 1
                or sites != row.changes["carbonate_ethylation"]
                or acid not in {a for a, *_ in graph.GetSubstructMatches(Chem.MolFromSmarts("[OH]C(=O)c"))}
                or phenol not in {a for a, _ in graph.GetSubstructMatches(Chem.MolFromSmarts("[OH]c"))}
                or attack != {"phenoxide O-ethylation": phenol, "carboxylate O-ethylation": acid}.get(row.template)
                or sorted(row.changes["coproducts"]) != sorted(["O=C([O-])O"] * 2 + ["[Br-]", "O"])):
            return None, "SN2", "Check acid, phenol, attack site and workup."
        graph.GetAtomWithIdx(attack).SetNumExplicitHs(0)
        end = graph.AddAtom(Chem.Atom(6))
        graph.AddBond(attack, end, Chem.BondType.SINGLE)
        graph.AddBond(end, graph.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        return graph, "SN2", "Verified monoethylation at the specified oxygen after workup."
    if key == "NaOH/H2O then H3O+" or row.template == "acidified ester saponification":
        mol = inputs[0]
        # Find the ester bonds from the alkyl side, independently of the prediction sites.
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts(
            "[CX4;!H0;!$(C(-O)-O)]-[OX2]-[CX3;H1,$(C-[c,CX4])]=[OX1]"))
        pairs = sorted((c, o) for _, o, c, _ in sites)
        n = len(pairs)
        spectators = mol.GetSubstructMatches(Chem.MolFromSmarts("[c]-[F,Cl,Br]"))
        if (key != "NaOH/H2O then H3O+" or row.template != "acidified ester saponification"
                or len(inputs) != 1 or len(Chem.GetMolFrags(mol)) != 1 or not n
                or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
                or sum(a.GetAtomicNum() not in (1, 6) for a in mol.GetAtoms()) != 2 * n + len(spectators)
                or (spectators and mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-c")))
                or sorted(row.changes.get("broken_bonds", ())) != pairs
                or sorted(row.changes.get("formed_bonds", ())) != [(c, "hydroxide oxygen") for c, _ in pairs]
                or row.changes.get("net_inputs") != ".".join(["[OH-].[OH3+]"] * n)
                or row.changes.get("coproducts") != ("O",) * n):
            return None, "", "Check ester sites, complete cleavage and acid workup stoichiometry."
        bonds = [mol.GetBondBetweenAtoms(c, o).GetIdx() for c, o in pairs]
        graph = Chem.RWMol(Chem.FragmentOnBonds(mol, bonds, addDummies=False))
        for c, o in pairs:
            graph.GetAtomWithIdx(o).SetNumExplicitHs(1)
            graph.GetAtomWithIdx(c).SetNumExplicitHs(mol.GetAtomWithIdx(c).GetNumExplicitHs())
            graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        return graph, "nucleophilic acyl substitution", "Checked acid and alcohol groups after workup."
    if "haloform" in row.changes:
        graph = Chem.RWMol(inputs[0])
        sites = tuple(_site(row, i) for i in (1, 2, 3))
        acid = key == "I2/NaOH then H3O+"
        extras = ["IC(I)I"] + ["[I-]"] * 3 + ["O"] * (3 + acid)
        if (key not in {"I2/NaOH", "I2/NaOH then H3O+"} or sites != row.changes["haloform"]
                or sites not in graph.GetSubstructMatches(Chem.MolFromSmarts("[CX3;$(C(-[#6])(-[#6])=O)](=O)[CH3]"),
                                                          uniquify=False)
                or sorted(row.changes["coproducts"]) != sorted(extras)):
            return None, "", "Check the methyl ketone site, workup and iodoform coproducts."
        oxygen = Chem.Atom(8)
        oxygen.SetFormalCharge(0 if acid else -1)
        graph.ReplaceAtom(sites[2], oxygen)
        Chem.SanitizeMol(graph)
        return graph, "haloform cleavage", "Verified loss of methyl carbon and workup-specific oxygen charge."
    if key == "Ac2O (excess)/pyridine":
        mol = inputs[0]
        sites = {i for i, in mol.GetSubstructMatches(Chem.MolFromSmarts(
            "[$([NH2]-[CX4]),$([NH](-[CX4])-[CX4]),$([OH]-[CX4])]"))}
        n = len(sites)
        order = row.changes.get("acetyl_sites", ())
        if (len(inputs) != 1 or not n or len(order) != n or set(order) != sites
                or row.template != "exhaustive N/O acetylation"
                or row.sites != {i: (0, s) for i, s in enumerate(order, 1)}
                or row.changes.get("net_inputs") != ".".join(["CC(=O)OC(C)=O"] * n)
                or row.changes.get("coproducts") != ("CC(=O)O",) * n):
            return None, "", "Check acetylation sites, anhydride equivalents and acid coproducts."
        graph = Chem.RWMol(mol)
        for i in sites:
            atom = graph.GetAtomWithIdx(i)
            atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
            c = graph.GetNumAtoms()
            graph.InsertMol(Chem.MolFromSmiles("C(C)=O"))
            graph.AddBond(i, c, Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        return graph, "nucleophilic acyl substitution", "Checked one acetyl group per free nitrogen or oxygen."
    if key == "acyl chloride + nucleophile" and row.template in {
            "acylation by amine", "acylation by alcohol", "acylation by thiol"}:
        from ._acyl_exchange import _chloride_endpoint
        return _chloride_endpoint(inputs, row)
    if "acyl_exchange" in row.changes:
        # Independent net edit, without executing the proposed electron path.
        mol = inputs[0]
        graph = Chem.RWMol(mol)
        name = row.template
        c, o, x = row.changes["acyl_exchange"]
        invalid = None, "", "Incorrect acyl site, leaving group or reagent."
        opening = key == "amine, heat (lactone)"
        site = "[CX3;r5,r6](=O)@[OX2]" if opening else "[CX3](=O)!@[O,N,Cl]"
        if ((c, o, x) != tuple(_site(row, i) for i in (1, 2, 3))
                or (c, o, x) not in mol.GetSubstructMatches(Chem.MolFromSmarts(site))):
            return invalid
        leaving = mol.GetAtomWithIdx(x).GetSymbol()
        expected_name = {
            ("MeOH/H+", "O"): "methyl ester formation",
            ("EtOH/H+", "O"): "ethyl ester formation",
            ("primary alcohol/H+", "O"): "primary alkyl ester formation",
            ("H2O/H+", "Cl"): "acid chloride hydrolysis",
            ("H2O/H+", "O"): "ester hydrolysis",
            ("H2O/H+", "N"): "amide hydrolysis",
            ("aqueous HCl, heat (amide)", "N"): "amide hydrolysis",
            ("NaOAc", "Cl"): "acetate acylation",
            ("acyl chloride + nucleophile", "O"): "ester aminolysis",
            ("amine, heat (lactone)", "O"): "ester aminolysis",
        }.get((key, leaving))
        if name != expected_name:
            return invalid
        fischer = key in {"MeOH/H+", "EtOH/H+", "primary alcohol/H+"}
        if key == "primary alcohol/H+":
            if len(inputs) != 2 or mol.GetAtomWithIdx(x).GetTotalNumHs() != 1:
                return invalid
            donor = inputs[1]
            index = _site(row, 4, 1)
            if (index,) not in donor.GetSubstructMatches(Chem.MolFromSmarts("[OH;$([OH]-[CH2,CH3])]")):
                return invalid
        elif fischer:
            if mol.GetAtomWithIdx(x).GetTotalNumHs() != 1:
                return invalid
            donor = Chem.MolFromSmiles("CO" if key == "MeOH/H+" else "CCO")
            index = donor.GetNumAtoms() - 1
        elif name == "ester aminolysis":
            if len(inputs) != 2:
                return invalid
            donor = inputs[1]
            match = donor.GetSubstructMatch(Chem.MolFromSmarts("[NH,NH2]"))
            if not match:
                return invalid
            index = match[0]
        else:
            donor = Chem.MolFromSmiles("OC(C)=O" if key == "NaOAc" else "O")
            index = 0
        graph.RemoveBond(c, x)
        if opening:
            if row.changes.get("coproducts") != () or row.changes.get("net_inputs"):
                return invalid
            graph.GetAtomWithIdx(x).SetNumExplicitHs(1)
        if fischer or name == "ester hydrolysis":
            # Check the detached fragment independently, including labeled oxygen.
            leaving_atom = graph.GetAtomWithIdx(x)
            leaving_atom.SetNoImplicit(False)
            leaving_atom.SetNumExplicitHs(0)
            leaving_atom.UpdatePropertyCache()
            detached = next(part for part in Chem.GetMolFrags(graph) if x in part)
            byproduct = Chem.CanonSmiles(Chem.MolFragmentToSmiles(graph, atomsToUse=detached))
            if (sorted(row.changes["coproducts"]) != sorted([byproduct, "[OH3+]"])
                    or Chem.CanonSmiles(row.changes["net_inputs"]) != Chem.CanonSmiles(
                        "[OH3+]" if key == "primary alcohol/H+" else Chem.MolToSmiles(donor) + ".[OH3+]")):
                return invalid
        graph.InsertMol(donor)
        graph.GetAtomWithIdx(mol.GetNumAtoms() + index).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(mol.GetNumAtoms() + index).SetNoImplicit(False)
        graph.AddBond(c, mol.GetNumAtoms() + index, Chem.BondType.SINGLE)
        parts = Chem.GetMolFrags(graph)
        keep = next(part for part in parts if c in part)
        target = Chem.MolFromSmiles(Chem.MolFragmentToSmiles(graph, atomsToUse=keep))
        mechanism = "acid-catalyzed alcohol addition" if fischer else "nucleophilic acyl substitution"
        return target, mechanism, "Checked replacement at the original acyl carbon."
    return _other_endpoint(row, inputs, key, solvent)


def _allylic_endpoint(row, mol, key):
    """Reconstruct the heavy-atom changes without using the electron ledger."""
    invalid = None, "", "Incorrect allylic sites, migrating group or leaving group."
    sites = [_site(row, i) for i in range(1, len(row.sites)+1)]
    if len(sites) < 4 or any(i is None or not 0 <= i < mol.GetNumAtoms() for i in sites):
        return invalid
    x, a, b, c, *tail = sites
    name = row.template
    pattern = "[OH]-[CH]-C=C" if key == "HBr" else "[Br,I]-[CX4]-C=C"
    if (tuple(sites[:4]) not in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            or row.changes["allylic_path"] != name):
        return invalid
    graph = Chem.RWMol(mol)
    graph.ReplaceAtom(x, Chem.Atom(7))
    if key == "NaNH2" and name == "direct allylic amination" and not tail:
        graph.GetAtomWithIdx(a).InvertChirality()
        mechanism = "SN2"
    else:
        graph.RemoveBond(x, a)
        graph.ReplaceAtom(a, Chem.Atom(6))
        if key == "HBr" and len(tail) in (2, 3, 4):
            end, donor, *shift = tail
            if end not in (a, c) or not mol.GetBondBetweenAtoms(end, donor) or donor == b:
                return invalid
            if end == c:
                graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
                graph.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.SINGLE)
            mechanism = ("E1", "E1 with hydride shift", "E1 with methyl shift")[len(shift)]
            if name != "allylic dehydration" + mechanism[2:]:
                return invalid
            if shift:
                if mol.GetAtomWithIdx(donor).GetTotalNumHs() != 2-len(shift):
                    return invalid
                if len(shift) == 2:
                    group = shift[1]
                    if not mol.GetBondBetweenAtoms(donor, group) or mol.GetAtomWithIdx(group).GetTotalNumHs() != 3:
                        return invalid
                    graph.RemoveBond(donor, group)
                    graph.AddBond(end, group, Chem.BondType.SINGLE)
                end, donor = donor, shift[0]
            if not graph.GetBondBetweenAtoms(end, donor) or not mol.GetAtomWithIdx(donor).GetTotalNumHs():
                return invalid
            graph.ReplaceAtom(end, Chem.Atom(6))
            graph.ReplaceAtom(donor, Chem.Atom(6))
            graph.GetBondBetweenAtoms(end, donor).SetBondType(Chem.BondType.DOUBLE)
        elif (key, name) in {("AgNO3", "silver-assisted elimination"),
                            ("NaNH2", "local allylic elimination")} and len(tail) == 1:
            beta, = tail
            if not mol.GetBondBetweenAtoms(a, beta) or beta in (b, x) or not mol.GetAtomWithIdx(beta).GetTotalNumHs():
                return invalid
            graph.ReplaceAtom(beta, Chem.Atom(6))
            graph.GetBondBetweenAtoms(a, beta).SetBondType(Chem.BondType.DOUBLE)
            mechanism = "E1" if key == "AgNO3" else "E2"
        elif key == "NaNH2":
            graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
            graph.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.SINGLE)
            if name == "shifted allylic amination" and not tail:
                graph.AddBond(c, x, Chem.BondType.SINGLE)
                mechanism = "SN2′"
            elif name == "conjugated vinylogous elimination" and len(tail) == 1:
                alpha, = tail
                if not any(hit[:2] == (c, alpha) for hit in mol.GetSubstructMatches(
                        Chem.MolFromSmarts("C-[CH2]-C(=O)C"))):
                    return invalid
                graph.ReplaceAtom(alpha, Chem.Atom(6))
                graph.GetBondBetweenAtoms(c, alpha).SetBondType(Chem.BondType.DOUBLE)
                mechanism = "1,4 elimination"
            else:
                return invalid
        else:
            return invalid
        if not graph.GetAtomWithIdx(x).GetDegree():
            graph.RemoveAtom(x)
    if Chem.SanitizeMol(graph, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return invalid
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, mechanism, "Mapped allylic endpoint; new alkene geometries are possibilities only."


def _other_endpoint(row, inputs, key, solvent=""):
    from . import _alkylate_reduce, _redox_review
    if key == _alkylate_reduce._KEY:
        return _redox_review._alkylated(inputs, row)
    redox = _redox_review._endpoint(inputs, row, key)
    if redox is not None:
        return redox
    mol = inputs[0]
    graph = Chem.RWMol(mol)
    name = row.template
    if "allylic_path" in row.changes:
        return _allylic_endpoint(row, mol, key)
    if (key in {"Na/NH3", "Lindlar", "HBr/ROOR"} and len(inputs) == 1
            and len(Chem.GetMolFrags(mol)) == 1
            and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() and not a.GetIsotope()
                    and not a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE and
                    (key == "HBr/ROOR" or not b.GetIsAromatic()) for b in mol.GetBonds()) == 1):
        if key == "HBr/ROOR" and name in {"anti-Markovnikov HBr addition", "alternative radical HBr addition"}:
            a, b = _site(row, 1), _site(row, 2)
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts("C=C"), uniquify=False)
            if ((a, b) not in matches or (mol.GetAtomWithIdx(a).GetDegree() > mol.GetAtomWithIdx(b).GetDegree())
                    != (name == "alternative radical HBr addition")):
                return None, "radical addition", "Incorrect radical addition site or orientation."
            bond = graph.GetBondBetweenAtoms(a, b)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondType(Chem.BondType.SINGLE)
            for index in (a, b):
                graph.ReplaceAtom(index, Chem.Atom(6))
            graph.AddBond(a, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(graph)
            return graph, "radical addition", "Br at the recorded terminus, H at the radical site; faces unresolved."
        if name in {"Lindlar reduction", "dissolving metal reduction"}:
            chain = tuple(_site(row, i) for i in range(1, 5))
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]-C#!@C-[#6]"), uniquify=False)
            if chain not in matches or (key == "Lindlar") != (name == "Lindlar reduction"):
                return None, "partial reduction", "Incorrect alkyne or reduction profile."
            left, a, b, right = chain
            bond = graph.GetBondBetweenAtoms(a, b)
            bond.SetBondType(Chem.BondType.DOUBLE)
            for index in (a, b):
                graph.GetAtomWithIdx(index).SetNoImplicit(False)
            if bond.GetBeginAtomIdx() != a:
                left, right = right, left
            bond.SetStereoAtoms(left, right)
            bond.SetStereo(Chem.BondStereo.STEREOZ if key == "Lindlar" else Chem.BondStereo.STEREOE)
            Chem.SanitizeMol(graph)
            Chem.SetDoubleBondNeighborDirections(graph)
            return graph, "partial reduction", "Checked alkene geometry against the two flanking carbons."
    if name in {"cyclic direct capture", "cyclic hydride shift capture"}:
        mechanism = "SN1"
        alpha, center = _site(row, 1), _site(row, 2)
        invalid = None, mechanism, "Inconsistent cyclic solvolysis site, donor or capture face."
        hits = [(a, x, b) for a, x, b in mol.GetSubstructMatches(
            Chem.MolFromSmarts("[CH;R]([Br,I])-[CH;R;D3]")) if a == alpha]
        if len(hits) != 1 or (alpha if name == "cyclic direct capture" else hits[0][2]) != center:
            return invalid
        x = hits[0][1]
        formed = row.changes.get("formed_bonds", [])
        group = next((g for i, g in formed if i == center), None)
        if key == "NaCl" and solvent not in {"methanol", "meoh", "ch3oh"}:
            return invalid
        broken = [(alpha, x)]
        expected = [(center, group)]
        if center != alpha:
            broken.append((center, "H"))
            expected.append((alpha, "H"))
        if broken != row.changes.get("broken_bonds") or expected != formed:
            return invalid
        if group not in {"MeOH": ("OC",), "EtOH": ("OCC",), "NaCl": ("OC", "Cl")}.get(key, ()):
            return invalid
        face = row.changes.get("ring_face")
        if face not in (0, 1, 2):
            return invalid
        graph.RemoveBond(alpha, x)
        for i in {alpha, center}:
            graph.ReplaceAtom(i, Chem.Atom(6))
        graph.InsertMol(Chem.MolFromSmiles(group))
        graph.AddBond(center, mol.GetNumAtoms(), Chem.BondType.SINGLE)
        graph.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.values[face])
        graph.RemoveAtom(x)
    elif key == "9-BBN/H2O2" and name == "terminal alkene hydroboration":
        mechanism = name
        terminal, inner = _site(row, 1), _site(row, 2)
        if (inner, terminal) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH;D2]=[CH2;D1]")):
            return None, mechanism, "Expected the incoming oxygen at a terminal methylene."
        graph.GetBondBetweenAtoms(terminal, inner).SetBondType(Chem.BondType.SINGLE)
        graph.GetAtomWithIdx(inner).SetNumExplicitHs(graph.GetAtomWithIdx(inner).GetTotalNumHs() + 1)
        graph.AddBond(terminal, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    elif key == "9-BBN/H2O2" and name == "terminal alkyne hydroboration":
        mechanism = name
        a, b, c = (_site(row, i) for i in (1, 2, 3))
        if (a, b, c) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH;D1]#C-[#6]")):
            return None, mechanism, "Expected a terminal alkyne with the stated carbon neighbor."
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
        graph.GetAtomWithIdx(b).SetNoImplicit(False)
        graph.AddBond(a, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    elif key == "H2O/H+" and name == "alkene hydration":
        mechanism = "polar addition"
        a, b = _site(row, 1), _site(row, 2)
        if (a, b) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[C;+0]=[C;+0]"), uniquify=False):
            return None, mechanism, "Expected direct water capture at a carbon of the starting alkene."
        bond = graph.GetBondBetweenAtoms(a, b)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondType(Chem.BondType.SINGLE)
        graph.GetAtomWithIdx(b).SetNoImplicit(False)
        graph.AddBond(a, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    elif key == "Br2/hv" and name == "radical bromination":
        mechanism = "radical substitution"
        a = _site(row, 1)
        if (a,) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;!H0]")):
            return None, mechanism, "Expected an sp3 C–H bond for abstraction."
        atom = graph.GetAtomWithIdx(a)
        if not atom.GetTotalNumHs():
            return None
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
        atom.SetNoImplicit(True)
        graph.AddBond(a, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    elif key == "Ag2CO3 on Celite" and name in {"oxidative lactonization", "Fetizon alcohol oxidation"}:
        mechanism = "alcohol oxidation"
        c, o = _site(row, 1), _site(row, 2)
        pairs = mol.GetSubstructMatches(Chem.MolFromSmarts("[C;H1,H2][OH]"))
        cyclic = name == "oxidative lactonization"
        if (c, o) not in pairs or len(pairs) not in (1, 2) or cyclic and len(pairs) != 2:
            return None, mechanism, "Expected the mapped alcohol."
        graph.ReplaceAtom(c, Chem.Atom(6))
        graph.ReplaceAtom(o, Chem.Atom(8))
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
        if cyclic:
            other, ring_o = _site(row, 3), _site(row, 4)
            if ((other, ring_o) not in pairs or other == c
                    or mol.GetAtomWithIdx(c).GetTotalNumHs() != 2
                    or len(Chem.GetShortestPath(mol, o, ring_o)) not in (6, 7, 8)):
                return None, mechanism, "Expected a primary alcohol and a second OH within closure range."
            graph.ReplaceAtom(ring_o, Chem.Atom(8))
            aldehyde = Chem.MolToSmiles(graph)
            graph.AddBond(c, ring_o, Chem.BondType.SINGLE)
            lactol = Chem.RWMol(graph)
            lactol.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
            stages = row.changes.get("steps", ())
            if [s.get("product") for s in stages] != [aldehyde, Chem.MolToSmiles(lactol), row.products[0]]:
                return None, mechanism, "Hydroxy aldehyde, lactol or final ester does not match the mapped path."
    elif key == "H2/RhCl(PPh3)3" and name == "Wilkinson hydrogenation":
        mechanism = "homogeneous hydrogenation"
        a, b = _site(row, 1), _site(row, 2)
        if (a, b) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]=[#6]"), uniquify=False):
            return None, mechanism, "Expected a mapped alkene."
        bond = graph.GetBondBetweenAtoms(a, b)
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        for i in (a, b):
            graph.ReplaceAtom(i, Chem.Atom(6))
    elif key == "Zn/AcOH" and name == "alpha debromination":
        mechanism = "reductive debromination"
        a, x, c = (_site(row, i) for i in (1, 2, 3))
        if not any(hit[:3] == (a, x, c) for hit in mol.GetSubstructMatches(
                Chem.MolFromSmarts("[CX4;!H0]([Br])-C(=O)[#6]"))):
            return None, mechanism, "Expected bromine alpha to the ketone."
        graph.ReplaceAtom(a, Chem.Atom(6))
        graph.RemoveAtom(x)
    elif name == "CBS ketone reduction" and key.endswith("-2-methyl-CBS"):
        mechanism = "asymmetric carbonyl reduction"
        c, o = _site(row, 1), _site(row, 2)
        if not any(hit[1:3] == (c, o) for hit in mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)[#6]"))):
            return None, mechanism, "Expected the selected ketone."
        graph.ReplaceAtom(c, Chem.Atom(6))
        graph.ReplaceAtom(o, Chem.Atom(8))
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    elif name in {"Cbz removal", "Cbz removal and hydrogenation"} and key in {"H2/Pd-C", "H2/Pd-C (excess)"}:
        mechanism = "Cbz hydrogenolysis"
        n, c, o, benzyl = (_site(row, i) for i in range(1, 5))
        if not any((i, j, k, l) == (n, c, o, benzyl) for i, j, _, k, l, _ in
                   mol.GetSubstructMatches(Chem.MolFromSmarts("NC(=O)O[CH2]c"))):
            return None, mechanism, "Expected a benzyl carbamate."
        if name.endswith("hydrogenation"):
            a, b = _site(row, 5), _site(row, 6)
            if (a, b) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C"), uniquify=False):
                return None, mechanism, "Expected the accompanying alkene."
            bond = graph.GetBondBetweenAtoms(a, b)
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            for i in (a, b):
                graph.ReplaceAtom(i, Chem.Atom(6))
        graph.RemoveBond(n, c)
        graph.ReplaceAtom(n, Chem.Atom(7))
        removed = next(f for f in Chem.GetMolFrags(graph) if c in f)
        for i in sorted(removed, reverse=True):
            graph.RemoveAtom(i)
    elif key in {"MeOH/H+", "EtOH/H+"}:
        mechanism = "acid-catalyzed alcohol addition"
        c = _site(row, 1)
        group = "dimethyl" if key == "MeOH/H+" else "diethyl"
        queries = {f"aldehyde {group} acetal formation": "[CH](=O)[#6]",
                   f"ketone {group} ketal formation": "C(=O)([#6])[#6]"}
        if name not in queries:
            return None
        match = next((s for s in mol.GetSubstructMatches(Chem.MolFromSmarts(queries[name]))
                      if s[0] == c), None)
        if not match:
            return None, mechanism, "Expected the specified carbonyl at this site."
        graph.RemoveAtom(match[1])
        c -= int(match[1] < c)
        for _ in range(2):
            oxygen = graph.AddAtom(Chem.Atom(8))
            graph.AddBond(c, oxygen, Chem.BondType.SINGLE)
            carbon = graph.AddAtom(Chem.Atom(6))
            graph.AddBond(oxygen, carbon, Chem.BondType.SINGLE)
            if key == "EtOH/H+":
                graph.AddBond(carbon, graph.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
    elif key == "NaOAc" and name == "allylic halide ionization and elimination":
        beta, center, x = (_site(row, i) for i in range(1, 4))
        mechanism = "E1"
        if (beta, center, x) not in mol.GetSubstructMatches(
                Chem.MolFromSmarts("[CX4;!H0]-[CX4;$(C-C=C)]-[Cl,Br,I]")):
            return None, mechanism, "Expected an allylic halide and beta hydrogen."
        graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
        for i in (center, beta):
            graph.ReplaceAtom(i, Chem.Atom(6))
        graph.RemoveAtom(x)
    elif key == "H2O/H+" and name == "tethered acetal hydrolysis":
        mechanism = "acetal hydrolysis"
        c, left, right = (_site(row, i) for i in (1, 2, 3))
        if c is None or not 0 <= c < mol.GetNumAtoms():
            return None, mechanism, "Missing acetal center."
        arms = {a.GetIdx() for a in mol.GetAtomWithIdx(c).GetNeighbors()
                if a.GetAtomicNum() == 8 and a.GetDegree() == 2 and a.IsInRing()}
        if (len(arms) != 2 or arms != {left, right} or row.changes.get("carbonyl_at") != c
                or row.changes.get("broken_bonds") != [(c, left), (c, right)]
                or row.changes.get("net_inputs") != "O.[OH3+]"
                or row.changes.get("coproducts") != ("[OH3+]",)):
            return None, mechanism, "Check both ring oxygens, the acetal carbon and acid return."
        for o in arms:
            graph.RemoveBond(c, o)
            graph.GetAtomWithIdx(o).SetNumExplicitHs(1)
        if len(Chem.GetMolFrags(graph)) != 1:
            return None, mechanism, "Both alcohol arms must stay on the carbon skeleton."
        graph.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        # Recover the two cis substituents independently via the path around
        # the original double bond, without reading the predicted product.
        for bond in mol.GetBonds():
            if bond.GetBondType() != Chem.BondType.DOUBLE or not bond.IsInRing():
                continue
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            cut = Chem.RWMol(mol)
            cut.RemoveBond(i, j)
            route = Chem.GetShortestPath(cut, i, j)
            if 5 <= len(route) <= 7:
                alkene = graph.GetBondBetweenAtoms(i, j)
                alkene.SetStereoAtoms(route[1], route[-2])
                alkene.SetStereo(Chem.BondStereo.STEREOCIS)
        Chem.SetDoubleBondNeighborDirections(graph)
    elif (key == "H2O/H+" and name in {"dimethyl acetal hydrolysis", "diethyl acetal hydrolysis"}
          and "net_inputs" in row.changes):
        mechanism = name
        c, neighbor = _site(row, 1), _site(row, 2)
        chain, alcohol = ("[CH3]", "CO") if name.startswith("dimethyl") else ("[CH2][CH3]", "CCO")
        sites = [arm for center, *arm in mol.GetSubstructMatches(
            Chem.MolFromSmarts("[CX4]-[OX2]-" + chain), uniquify=False) if center == c]
        implicit = len(row.products) == 1
        extras = (alcohol, alcohol, "[OH3+]") if implicit else ("[OH3+]",)
        if (len(sites) != 2 or neighbor is None or mol.GetBondBetweenAtoms(c, neighbor) is None
                or (not implicit and row.products[1:] != (alcohol, alcohol))
                or mol.GetAtomWithIdx(neighbor).GetAtomicNum() != 6
                or row.changes["net_inputs"] != "O.[OH3+]" or row.changes.get("coproducts") != extras):
            return None, mechanism, "Expected two matching alkoxy groups, a carbon neighbor and catalytic hydronium."
        for oxygen, *_ in sites:
            graph.RemoveBond(c, oxygen)
        graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        if implicit:
            for index in sorted((i for pair in sites for i in pair), reverse=True):
                graph.RemoveAtom(index)
    elif key == "H2O/H+" and name in {
            "cyclic acetal deprotection", "cyclic ketal deprotection", "ketal hydrolysis with conjugation"}:
        mechanism = name
        aldehyde = name == "cyclic acetal deprotection"
        shift = name == "ketal hydrolysis with conjugation"
        carbon = _site(row, 1 if aldehyde else 2)
        rings = [ring for ring in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]1O[CH2][CH2]O1"))
                 if ring[0] == carbon]
        if not rings:
            return None  # Other protecting diols are outside this inventory check.
        center = mol.GetAtomWithIdx(carbon)
        neighbors = {a.GetIdx() for a in center.GetNeighbors() if a.GetAtomicNum() == 6}
        if (center.GetTotalNumHs() != int(aldehyde) or len(neighbors) != 2 - int(aldehyde)
                or not aldehyde and neighbors != {_site(row, 1), _site(row, 3)}):
            return None, mechanism, "Check the acetal carbon and its carbon neighbors."
        if shift:
            alpha, beta, gamma = (_site(row, i) for i in (3, 4, 5))
            if (carbon, alpha, beta, gamma) not in mol.GetSubstructMatches(
                    Chem.MolFromSmarts("[CX4]-[CX4;!H0]-C=C"), uniquify=False):
                return None, mechanism, "Check the allylic hydrogen and the alkene to be conjugated."
            graph.GetBondBetweenAtoms(alpha, beta).SetBondType(Chem.BondType.DOUBLE)
            alkene = graph.GetBondBetweenAtoms(beta, gamma)
            alkene.SetStereo(Chem.BondStereo.STEREONONE)
            alkene.SetBondType(Chem.BondType.SINGLE)
            for index in (alpha, gamma):
                atom = graph.GetAtomWithIdx(index)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        if not shift and "net_inputs" in row.changes:
            if (row.changes["net_inputs"] != "O.[OH3+]" or row.changes.get("coproducts") != ("[OH3+]",)
                    or row.products[1:] != ("OCCO",)):
                return None, mechanism, "Expected one released glycol and regenerated acid."
            for oxygen in (rings[0][1], rings[0][-1]):
                graph.RemoveBond(carbon, oxygen)
                graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(1)
        else:
            for index in sorted(rings[0][1:], reverse=True):
                graph.RemoveAtom(index)
    elif (key, name) in {("NaOMe", "terminal epoxide methoxide opening"), ("LiAlH4", "epoxide reduction")}:
        mechanism = "epoxide opening"
        carbon, retained, oxygen = (_site(row, i) for i in (1, 2, 3))
        if ((oxygen, carbon, retained) not in mol.GetSubstructMatches(
                Chem.MolFromSmarts("[O;r3]1[CH2][C]1"), uniquify=False)):
            return None, mechanism, "Expected nucleophilic attack at the epoxide CH2."
        graph.RemoveBond(carbon, oxygen)
        graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(1)
        if key == "LiAlH4":
            if (row.changes.get("net_inputs") != "[AlH4-].O"
                    or row.changes.get("coproducts") != ("[AlH3]", "[OH-]")):
                return None, mechanism, "Check hydride donor and separate aqueous workup."
            graph.GetAtomWithIdx(carbon).SetNumExplicitHs(3)
        else:
            incoming = graph.GetNumAtoms()
            graph.InsertMol(Chem.MolFromSmiles("OC"))
            graph.AddBond(carbon, incoming, Chem.BondType.SINGLE)
    elif key == "PBr3" and name == "PBr3 alcohol substitution":
        mechanism = name
        carbon = _site(row, 1)
        matches = [o for c, o in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;!H0;+0][OH;+0]"))
                   if c == carbon]
        if (len(matches) != 1 or _site(row, 2) != matches[0]
                or row.changes.get("net_inputs") != "P(Br)(Br)Br"):
            return None, mechanism, "Expected one alcohol leaving group at the substitution site."
        # Replace in place so no neighbor permutation is needed for inversion.
        graph.ReplaceAtom(matches[0], Chem.Atom(35))
        graph.GetAtomWithIdx(carbon).InvertChirality()
    elif key == "TsCl" and name == "alcohol tosylation":
        mechanism = "activation"
        carbon, oxygen = _site(row, 1), _site(row, 2)
        if (carbon, oxygen) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4][OH;+0]")):
            return None, mechanism, "Expected a free alcohol at the recorded site."
        graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(0)
        graph.InsertMol(Chem.MolFromSmiles("S(=O)(=O)c1ccc(C)cc1"))
        graph.AddBond(oxygen, mol.GetNumAtoms(), Chem.BondType.SINGLE)
    elif key == "ethylene glycol/H+" and name in {"cyclic acetal protection", "cyclic ketal protection"}:
        mechanism = "cyclic acetal protection"
        ketone = name == "cyclic ketal protection"
        carbon = _site(row, 2 if ketone else 1)
        pattern = "[#6][CX3](=O)[#6]" if ketone else "[CH;!$(C(=O)[!#6;!#1])]=O"
        sites = [s for s in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
                 if (ketone and s[1] == carbon and {s[0], s[3]} == {_site(row, 1), _site(row, 4)})
                 or (not ketone and s[0] == carbon)]
        if len(sites) != 1:
            return None, mechanism, "Expected the selected aldehyde or ketone and its carbon neighbors."
        start = mol.GetNumAtoms()
        graph.InsertMol(Chem.MolFromSmiles("OCCO"))
        for oxygen in (start, start + 3):
            graph.AddBond(carbon, oxygen, Chem.BondType.SINGLE)
        graph.RemoveAtom(sites[0][2 if ketone else 1])
    elif key == "DIBAL-H" and name == "DIBAL-H ester reduction":
        mechanism = "partial reduction"
        carbon, oxo = _site(row, 1), _site(row, 2)
        matches = [s for s in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)!@[OX2][#6]"))
                   if s[:2] == (carbon, oxo)]
        if len(matches) != 1:
            return None, mechanism, "Expected an acyclic ester bond at the selected carbonyl."
        graph.RemoveBond(carbon, matches[0][2])
        graph.GetAtomWithIdx(carbon).SetNumExplicitHs(1)
        for fragment in Chem.GetMolFrags(graph):
            if carbon not in fragment:
                for idx in sorted(fragment, reverse=True):
                    graph.RemoveAtom(idx)
                break
    elif (key, name) in _RING_SUBSTITUENTS:
        mechanism = "electrophilic aromatic substitution"
        ipso = _site(row, 1)
        if (len(inputs) != 1 or row.sites != {1: (0, ipso)}
                or (ipso,) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[cH;+0;D2]"))):
            return None, mechanism, "Ring substitution needs an aromatic carbon bearing H."
        graph.GetAtomWithIdx(ipso).SetNumExplicitHs(0)
        fragment = Chem.MolFromSmiles(_RING_SUBSTITUENTS[key, name])
        graph.InsertMol(fragment)
        graph.AddBond(ipso, mol.GetNumAtoms(), Chem.BondType.SINGLE)
    elif key == "HBr" and name == "terminal alkyne hydrobromination":
        mechanism = "alkyne addition"
        capture, end, adjacent = (_site(row, i) for i in (1, 2, 3))
        if (adjacent, capture, end) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]-C#[CH]")):
            return None, mechanism, "Expected terminal acetylene with bromine on its substituted carbon."
        graph.GetBondBetweenAtoms(capture, end).SetBondType(Chem.BondType.DOUBLE)
        graph.GetAtomWithIdx(end).SetNoImplicit(False)
        graph.AddBond(capture, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    elif key in {"HCl", "HBr"} and name == f"{key} addition with hydride shift":
        mechanism = "polar addition"
        a, b, donor = (_site(row, i) for i in (1, 2, 3))
        if (b, a, donor) not in mol.GetSubstructMatches(
                Chem.MolFromSmarts("[CH,CH2]=[CH]-[CH;X4;$(C([#6])([#6])[#6])]"), uniquify=False):
            return None, mechanism, "Expected a neighboring tertiary carbon with a transferable H."
        bond = graph.GetBondBetweenAtoms(a, b)
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        for i in (a, b, donor):
            graph.ReplaceAtom(i, Chem.Atom(6))
        graph.AddBond(donor, graph.AddAtom(Chem.Atom(key[1:])), Chem.BondType.SINGLE)
    elif (key, name) in {("HCl", "HCl addition"), ("HBr", "alkene hydrohalogenation")}:
        mechanism = "polar addition"
        capture, protonation = _site(row, 1), _site(row, 2)
        if (capture, protonation) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C"), uniquify=False):
            return None, mechanism, "Expected the two ends of one alkene."
        bond = graph.GetBondBetweenAtoms(capture, protonation)
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        graph.GetAtomWithIdx(protonation).SetNoImplicit(False)
        graph.AddBond(capture, graph.AddAtom(Chem.Atom(key[1:])), Chem.BondType.SINGLE)
    elif (key, name) in {("Br2", "conjugated diene 1,4 bromination"),
                         ("HCl", "conjugated diene 1,4 HCl addition"),
                         ("HBr", "conjugated diene 1,4 HBr addition")}:
        a, b, c, d = (_site(row, i) for i in range(1, 5))
        mechanism = "1,4 addition" if key == "Br2" else "polar addition"
        if (a, b, c, d) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C-C=C"), uniquify=False):
            return None, mechanism, "Expected a conjugated diene."
        for i, j in ((a, b), (d, c)):
            graph.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.SINGLE)
            graph.GetBondBetweenAtoms(i, j).SetStereo(Chem.BondStereo.STEREONONE)
            if i == a and key != "Br2":
                graph.GetAtomWithIdx(i).SetNoImplicit(False)
            else:
                halogen = Chem.Atom(17 if key == "HCl" else 35)
                graph.AddBond(i, graph.AddAtom(halogen), Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.DOUBLE)
    elif key == "DCl" and name == "conjugated diene DCl addition":
        a, b, c, d = (_site(row, i) for i in range(1, 5))
        mechanism = row.mechanism
        if (mechanism not in {"1,2 addition", "1,4 addition"} or
                (a, b, c, d) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C-C=C"), uniquify=False)):
            return None, mechanism, "Expected a conjugated diene."
        isotope = Chem.Atom(1)
        isotope.SetIsotope(2)
        graph.AddBond(a, graph.AddAtom(isotope), Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
        if mechanism == "1,4 addition":
            graph.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.DOUBLE)
            graph.GetBondBetweenAtoms(c, d).SetBondType(Chem.BondType.SINGLE)
        graph.AddBond(d if mechanism == "1,4 addition" else b, graph.AddAtom(Chem.Atom(17)), Chem.BondType.SINGLE)
    elif key == "HOAc" and name in {"acetic acid capture", "acetic acid elimination"}:
        center, leaving = _site(row, 1), _site(row, 2)
        mechanism = "SN1" if name.endswith("capture") else "E1"
        if (center, leaving) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;H0]-[Br,I,O]")):
            return None, mechanism, "Expected a tertiary leaving site."
        graph.RemoveBond(center, leaving)
        graph.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if mechanism == "SN1":
            graph.InsertMol(Chem.MolFromSmiles("CC(=O)O"))
            graph.AddBond(center, graph.GetNumAtoms()-1, Chem.BondType.SINGLE)
        else:
            beta = _site(row, 3)
            if (center, beta) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;H0]-[CX4;!H0]")):
                return None, mechanism, "Expected a beta hydrogen."
            graph.ReplaceAtom(beta, Chem.Atom(6))
            graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
        fragment = next(f for f in Chem.GetMolFrags(graph) if leaving in f)
        for i in sorted(fragment, reverse=True):
            graph.RemoveAtom(i)
    elif key in {"self-aldol addition", "self-aldol condensation"}:
        mechanism = key
        a, d, o = (_site(row, i) for i in range(1, 4))
        b, x = (_site(row, i, 1) for i in (4, 5))
        dry = key.endswith("condensation")
        invalid = None, key, "Expected two identical straight-chain carbonyls and an alpha donor."
        if (name != key or len(inputs) != 1 or (b, x) != (d, o)
                or (a, d, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3]-C=O"))):
            return invalid
        # Independently reconstruct the chain lengths from the two carbonyl substituents.
        arms = [n.GetIdx() for n in mol.GetAtomWithIdx(d).GetNeighbors() if n.GetIdx() != o]
        count = mol.GetNumAtoms() - 2
        if len(arms) not in (1, 2) or count % len(arms):
            return invalid
        arm = "C" * (count // len(arms))
        other = arm if len(arms) == 2 else ""
        if Chem.MolToSmiles(mol) != Chem.CanonSmiles(arm + "C(=O)" + other):
            return invalid
        branch = f"({arm[1:]})" if len(arm) > 1 else ""
        beta = "=C" if dry else "C(O)"
        target = other + "C(=O)C" + branch + beta + (f"({other})" if other else "") + arm
        return Chem.MolFromSmiles(target), mechanism, "Independent chain-length reconstruction."
    elif name in {"intramolecular aldol addition", "intramolecular aldol condensation"}:
        mechanism = name
        a, d, o, b, x = (_site(row, i) for i in range(1, 6))
        dry = name.endswith("condensation")
        if (key not in {"intramolecular aldol", name}
                or (a, d, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[C;!$(C-O)]=O"))
                or (b, x) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[C;!$(C-O)]=O"))
                or d == b or mol.GetAtomWithIdx(a).GetTotalNumHs() <= int(dry)
                or len(Chem.GetShortestPath(mol, a, b)) not in (5, 6)):
            return None, mechanism, "Expected a viable enolate and a second carbonyl."
        graph.ReplaceAtom(a, Chem.Atom(6))
        graph.AddBond(a, b, Chem.BondType.DOUBLE if dry else Chem.BondType.SINGLE)
        if dry:
            graph.RemoveAtom(x)
        else:
            graph.GetBondBetweenAtoms(b, x).SetBondType(Chem.BondType.SINGLE)
    elif name == "allylic fluoride displacement" and key == "KF":
        mechanism = "SN2′"
        end, middle, center, oxygen = (_site(row, n) for n in range(1, 5))
        pattern = Chem.MolFromSmarts("[CH2]=[CH]-[C;H0]-O-C(=O)")
        if not any(hit[:4] == (end, middle, center, oxygen) for hit in mol.GetSubstructMatches(pattern)):
            return None, mechanism, "Expected a terminal allylic ester."
        graph.RemoveBond(center, oxygen)
        graph.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
        graph.GetBondBetweenAtoms(end, middle).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(center, middle).SetBondType(Chem.BondType.DOUBLE)
        graph.AddBond(end, graph.AddAtom(Chem.Atom(9)), Chem.BondType.SINGLE)
    elif name == "activated methylene deprotonation" and key in {"KH", "NaH"}:
        mechanism = name
        c = _site(row, 1)
        anchors = {i for i, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("[C,P]=O"))}
        anchors.update(i for i, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("C#N")))
        if c is None or mol.GetAtomWithIdx(c).GetTotalNumHs() != 2 or len(anchors) != 2 or (
                {n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors()} != anchors):
            return None, mechanism, "Expected a methylene between two stabilizing groups."
        atom = graph.GetAtomWithIdx(c)
        atom.SetNumExplicitHs(1)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(-1)
    elif name == "benzylic alcohol bromination" and key == "HBr":
        mechanism = "benzylic substitution"
        c, o = _site(row, 1), _site(row, 2)
        if (c, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2;$(Cc)]-[OH]")):
            return None, mechanism, "Expected a primary benzylic alcohol."
        graph.ReplaceAtom(o, Chem.Atom(35))
    elif (name, key) in {("hydroxide alkoxide closure", "NaOH"),
                          ("epoxide opening then ether closure", "RLi")}:
        mechanism = "intramolecular SN2"
        oxygen, carbon, leaving = (_site(row, i) for i in (1, 5, 6))
        if (carbon, leaving) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2]-[Cl,Br,I]")):
            return None, mechanism, "Expected a primary halide."
        if key == "RLi":
            attack, retained = _site(row, 2), _site(row, 3)
            donor, li = _site(row, 4, 1), _site(row, 7, 1)
            if (len(inputs) != 2 or (oxygen, attack, retained) not in mol.GetSubstructMatches(
                    Chem.MolFromSmarts("O1[CH2][CH]1")) or (donor, li) not in inputs[1].GetSubstructMatches(
                    Chem.MolFromSmarts("[CH2,CH3][Li]")) or mol.GetAtomWithIdx(leaving).GetAtomicNum() != 17):
                return None, mechanism, "Expected attack at a terminal epoxide by an alkyl lithium."
            offset = mol.GetNumAtoms()
            graph.InsertMol(inputs[1])
            graph.RemoveBond(attack, oxygen)
            graph.AddBond(attack, offset + donor, Chem.BondType.SINGLE)
            graph.RemoveAtom(offset + li)
        elif (oxygen,) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]")):
            return None, mechanism, "Expected an alcohol oxygen."
        size = len(Chem.GetShortestPath(graph, oxygen, carbon))
        if size != row.changes.get("ring_size") or not (5 if key == "RLi" else 3) <= size <= 6:
            return None, mechanism, "Ring size disagrees with the tether."
        graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(0)
        graph.AddBond(oxygen, carbon, Chem.BondType.SINGLE)
        graph.RemoveAtom(leaving)
    elif (key in {"NaI", "KI", "NaBr"} and name == f"alkyl sulfonate SN2 ({key})") or (
            key in {"NaSMe", "NaSPh"} and name.startswith("sulfonate to ")):
        center = _site(row, 1)
        sites = [(o, s) for c, o, s, *_ in mol.GetSubstructMatches(
            Chem.MolFromSmarts("[CX4;!H0]-[O;D2]-S(=O)(=O)-[#6]")) if c == center]
        if len(sites) != 1:
            return None, "SN2", "Expected an alkyl sulfonate at the stated site."
        oxygen, sulfur = sites[0]
        if key in {"NaI", "KI", "NaBr"} and mol.GetAtomWithIdx(center).GetTotalNumHs() < 2:
            return None, "SN2", "Exchange requires a methyl or primary site."
        # Replace the ligand in its original neighbor slot. The separate
        # electron ledger instead cleaves C-O and leaves O on sulfur.
        graph.RemoveBond(oxygen, sulfur)
        _replace(graph, center, oxygen, _DONORS[key])
        ids = []
        pieces = Chem.GetMolFrags(graph, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=ids)
        if len(pieces) != 2:
            return None, "SN2", "The sulfonate must be detachable."
        target = pieces[next(i for i, group in enumerate(ids) if center in group)]
        Chem.SanitizeMol(target)
        return target, "SN2", (
            "Checked replacement at carbon, including inversion at a specified tetrahedral site.")
    elif name.startswith("halide to ") or name == "dehydrohalogenation":
        elimination = name == "dehydrohalogenation"
        mechanism = "SN2"
        if elimination:
            methanolic_ring = (key == "NaCl" and solvent in {"methanol", "meoh", "ch3oh"}
                               and any(a == _site(row, 2) for a, _, _ in mol.GetSubstructMatches(
                                   Chem.MolFromSmarts("[CH;R]([Br,I])-[CH;R;D3]"))))
            mechanism = "E1" if methanolic_ring or key in {"EtOH", "MeOH", "H2O"} else "E2"
        center = _site(row, 2 if elimination else 1)
        matches = [x for c, x in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[Cl,Br,I]"))
                   if c == center]
        if len(matches) != 1:
            return None
        leaving = matches[0]
        if elimination:
            beta = _site(row, 1)
            pairs = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;!H0]-[CX4]-[Cl,Br,I]"))
            if (beta, center, leaving) not in pairs:
                return None, mechanism, "No adjacent beta carbon bearing H at the stated site."
            if not graph.GetAtomWithIdx(beta).GetTotalNumHs():
                return None  # explicit isotopic hydrogen removal is ambiguous
            graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
            for i in (center, beta):
                atom = graph.GetAtomWithIdx(i)
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
            if key == "NaNH2":
                _anti_enone(mol, graph, center, beta, leaving)
            graph.RemoveAtom(leaving)
        elif key in _DONORS:
            _replace(graph, center, leaving, _DONORS[key])
        else:
            return None
    elif name == "Claisen condensation":
        mechanism = "self-Claisen condensation"
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3]C(=O)O[#6]"))
        if len(sites) != 1 or sites[0][:2] != (_site(row, 1), _site(row, 2)):
            return None, mechanism, "Expected an enolizable ester with two or more alpha hydrogens."
        alpha, acyl, _, leaving, _ = sites[0]
        donor = Chem.RWMol(mol)
        donor.RemoveBond(acyl, leaving)
        indices = []
        fragments = Chem.GetMolFrags(donor, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=indices)
        part = next(i for i, ids in enumerate(indices) if acyl in ids)
        electrophile = graph.GetNumAtoms() + indices[part].index(acyl)
        graph.InsertMol(fragments[part])
        graph.GetAtomWithIdx(alpha).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(alpha).SetNoImplicit(False)
        graph.AddBond(alpha, electrophile, Chem.BondType.SINGLE)
    elif name == "exhaustive N-alkylation":
        mechanism = name
        nitrogens = [a for a in graph.GetAtoms() if a.GetAtomicNum() == 7]
        if len(nitrogens) != 1 or nitrogens[0].GetIdx() != _site(row, 1):
            return None, mechanism, "Expected one amine nitrogen."
        nitrogen = nitrogens[0]
        nitrogen.SetFormalCharge(1)
        nitrogen.SetNumExplicitHs(0)
        fragment = Chem.MolFromSmiles("CC" if key == "EtBr excess/NaOH" else "C")
        for _ in range(4 - nitrogen.GetDegree()):
            start = graph.GetNumAtoms()
            graph.InsertMol(fragment)
            graph.AddBond(nitrogen.GetIdx(), start, Chem.BondType.SINGLE)
    elif name == "exhaustive alpha bromination" and key == "Br2 excess/NaOMe":
        mechanism = "enolate bromination"
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2]-C(=O)-[CX4;H0]"))
        if len(matches) != 1 or matches[0][:2] != (_site(row, 1), _site(row, 2)):
            return None, mechanism, "Expected one alpha methylene next to a ketone."
        alpha = matches[0][0]
        graph.GetAtomWithIdx(alpha).SetNumExplicitHs(0)
        for _ in range(2):
            graph.AddBond(alpha, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    elif key == "PCC (excess)" and name == "polyol oxidation":
        mechanism = "polyol oxidation"
        # Rebuild all alcohol sites independently of the proposed list.
        sites = {(a.GetNeighbors()[0].GetIdx(), a.GetIdx()) for a in mol.GetAtoms()
                 if a.GetAtomicNum() == 8 and a.GetDegree() == 1 and a.GetTotalNumHs() == 1
                 and a.GetNeighbors()[0].GetAtomicNum() == 6
                 and a.GetNeighbors()[0].GetTotalNumHs() in (1, 2)}
        edits = row.changes.get("bond_order_changes", ())
        if (not 2 <= len(sites) <= 4 or len(edits) != len(sites)
                or set(edits) != {(c, o, 1, 2) for c, o in sites}):
            return None, mechanism, "Expected each oxidizable alcohol exactly once."
        for c, o in sites:
            for i in (c, o):
                atom = graph.GetAtomWithIdx(i)
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
            graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
    elif key == "MnO2" and name in {"allylic alcohol oxidation", "benzyl alcohol oxidation"}:
        mechanism = "activated alcohol oxidation"
        allylic = name == "allylic alcohol oxidation"
        sites = tuple(_site(row, i) for i in range(1, 5 if allylic else 4))
        pattern = "C=C-[CX4]-[OH]" if allylic else "c-[CH2]-[OH]"
        if sites not in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern), uniquify=False):
            return None, mechanism, "Expected the indicated alcohol next to the activating pi system."
        c, o = sites[-2:]
        center, oxygen = (graph.GetAtomWithIdx(i) for i in (c, o))
        if (not center.GetTotalNumHs() or oxygen.GetDegree() != 1 or oxygen.GetFormalCharge()
                or any(a.GetIdx() != o and a.GetAtomicNum() not in (1, 6) for a in center.GetNeighbors())):
            return None, mechanism, "Expected an oxidizable alcohol with transferable C–H and O–H."
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for atom in (center, oxygen):
            atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
            atom.SetNoImplicit(True)
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
    elif key == "Jones" and name.startswith("Jones "):
        mechanism = "oxidation"
        c, o = _site(row, 1), _site(row, 2)
        pattern = {"Jones primary alcohol oxidation": "[CH2][OH]",
                   "Jones secondary alcohol oxidation": "[CH][OH]",
                   "Jones aldehyde oxidation": "[CH]=O"}.get(name)
        if not pattern or not name.startswith(key + " ") or (c, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)):
            return None, mechanism, "Expected an oxidizable carbon at the indicated site."
        for i in (c, o):
            atom = graph.GetAtomWithIdx(i)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
        if key == "Jones" and name != "Jones secondary alcohol oxidation":
            graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    elif name == "hot permanganate cleavage" and key == "KMnO4/heat":
        mechanism = "oxidative cleavage"
        # Rebuild from remaining carbon neighbours, independent of reported H counts and sites.
        cuts = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE]
        for i, j in cuts:
            graph.RemoveBond(i, j)
        for pair in cuts:
            for i in pair:
                atom = graph.GetAtomWithIdx(i)
                degree = atom.GetDegree()
                atom.SetNumExplicitHs(0)
                graph.AddBond(i, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
                if degree < 2:
                    graph.AddBond(i, graph.AddAtom(Chem.Atom(8)),
                                  Chem.BondType.DOUBLE if degree == 0 else Chem.BondType.SINGLE)
    elif name in {"lactone hydrolysis", "lactam hydrolysis", "LiAlH4 lactone reduction", "LiAlH4 ester reduction",
                  "ester hydrolysis", "amide hydrolysis"}:
        reduction = name.startswith("LiAlH4 ")
        mechanism = "hydride reduction" if reduction else name
        c, o, leaving = (_site(row, i) for i in (1, 2, 3))
        element = "N" if name in {"lactam hydrolysis", "amide hydrolysis"} else "O"
        bond = "@" if "lact" in name else "!@"
        if reduction and (key != "LiAlH4" or (c, o, leaving, _site(row, 5 if bond == "@" else 4))
                          not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2][#6]"))):
            return None, mechanism, "Expected an ester C–O bond and an alkoxy carbon."
        if (c, o, leaving) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C(=O)" + bond + element)):
            return None, mechanism, "Expected an acyl group at the indicated bond."
        graph.RemoveBond(c, leaving)
        atom = graph.GetAtomWithIdx(leaving)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        if reduction:
            graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
        else:
            graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    elif name in {"gamma lactonization", "delta lactonization"}:
        mechanism = "lactonization"
        oxygen, carbon = _site(row, 1), _site(row, 5 if name.startswith("gamma") else 6)
        acids = mol.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[OH]"))
        if (len(acids) != 1 or acids[0][0] != carbon or oxygen is None
                or len(Chem.GetShortestPath(mol, oxygen, carbon)) != (5 if name.startswith("gamma") else 6)):
            return None, mechanism, "Unexpected ring size or acid site."
        graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(0)
        graph.AddBond(oxygen, carbon, Chem.BondType.SINGLE)
        graph.RemoveAtom(acids[0][2])
    elif name == "enolate alkylation" and len(inputs) == 2:
        mechanism = "enolate C-alkylation"
        alpha, carbonyl, partner_c = _site(row, 1), _site(row, 2), _site(row, 4, 1)
        enolizable = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4;!H0]-[CX3](=O)"))
        leaving = [j for i, j in inputs[1].GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3][I,Br]"))
                   if i == partner_c]
        if (not any((i, j) == (alpha, carbonyl) for i, j, _ in enolizable) or len(leaving) != 1):
            return None, mechanism, "Check enolizable and primary electrophile sites."
        offset = graph.GetNumAtoms()
        graph.InsertMol(inputs[1])
        center = graph.GetAtomWithIdx(alpha)
        center.SetNoImplicit(False)
        center.SetNumExplicitHs(0)
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        graph.AddBond(alpha, offset + partner_c, Chem.BondType.SINGLE)
        graph.RemoveAtom(offset + leaving[0])
    elif name == "carboxylic acid Grignard quench":
        mechanism = "proton transfer"
        acids = mol.GetSubstructMatches(Chem.MolFromSmarts("O=C[OH]"))
        if (len(acids) != 1 or len(inputs) != 2 or acids[0][2] != _site(row, 1)
                or not inputs[1].HasSubstructMatch(Chem.MolFromSmarts("[#6][Mg][Cl,Br,I]"))):
            return None, mechanism, "Expected a single acid and an organomagnesium halide."
        oxygen = graph.GetAtomWithIdx(acids[0][2])
        oxygen.SetNumExplicitHs(0)
        oxygen.SetFormalCharge(-1)
    elif name == "polyene hydrogenation" and key in {"H2/Pd-C", "H2/Pd-C (excess)", "H2/Pt-C (excess)"}:
        mechanism = "hydrogenation"
        for bond in graph.GetBonds():
            if (bond.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
                    and bond.GetBeginAtom().GetAtomicNum() == bond.GetEndAtom().GetAtomicNum() == 6):
                bond.SetStereo(Chem.BondStereo.STEREONONE)
                bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetBondDir(Chem.BondDir.NONE)
    elif key in {"HCl (excess)", "HBr (excess)"}:
        mechanism = "double hydrohalogenation"
        site, other = _site(row, 1), _site(row, 2)
        if (site, other) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C#C"), uniquify=False):
            return None, mechanism, "Expected one alkyne at the stated sites."
        if mol.GetAtomWithIdx(site).GetDegree() < mol.GetAtomWithIdx(other).GetDegree():
            return None, mechanism, "Reversed terminal alkyne orientation."
        graph.GetBondBetweenAtoms(site, other).SetBondType(Chem.BondType.SINGLE)
        for i in (site, other):
            graph.GetAtomWithIdx(i).SetNumExplicitHs(0)
            graph.GetAtomWithIdx(i).SetNoImplicit(False)
        for _ in range(2):
            graph.AddBond(site, graph.AddAtom(Chem.Atom(17 if key.startswith("HCl") else 35)), Chem.BondType.SINGLE)
    elif name in _SURFACE:
        reagent, mechanism, pattern = _SURFACE[name]
        if reagent != key and not (key == "H2/Pt-C" and name == "alkene hydrogenation"):
            return None
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
        if len(matches) == 1:
            i, j = matches[0]
        elif key in {"Br2", "Cl2"}:
            i, j = _site(row, 1), _site(row, 2)
            if (i, j) not in matches and (j, i) not in matches:
                return None, mechanism, "Expected a local alkene addition site."
        else:
            return None
        graph.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(i, j).SetStereo(Chem.BondStereo.STEREONONE)
        if key == "mCPBA":
            oxygen = graph.AddAtom(Chem.Atom(8))
            for index in (i, j):
                graph.AddBond(index, oxygen, Chem.BondType.SINGLE)
        elif key in ("Br2", "Cl2", "D2/Pd-C"):
            for index in (i, j):
                ligand = Chem.Atom({"Br2": 35, "Cl2": 17, "D2/Pd-C": 1}[key])
                if key == "D2/Pd-C":
                    ligand.SetIsotope(2)
                graph.AddBond(index, graph.AddAtom(ligand), Chem.BondType.SINGLE)
        else:
            for index in (i, j):
                graph.GetAtomWithIdx(index).SetNoImplicit(False)
    elif name == "Wolff-Kishner reduction" and key == "NH2NH2/KOH/heat":
        mechanism = name
        c = _site(row, 2)
        hits = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3;H1,H0](=[O;D1])"))
        oxygen = next((o for i, o in hits if i == c), None)
        if oxygen is None:
            return None, mechanism, "Expected the original carbonyl carbon."
        neighbors = {a.GetIdx() for a in mol.GetAtomWithIdx(c).GetNeighbors() if a.GetIdx() != oxygen}
        if (not neighbors or any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in neighbors)
                or neighbors != {_site(row, i) for i in (1, 3) if i in row.sites}):
            return None, mechanism, "Expected the carbon substituents of an aldehyde or ketone."
        graph.GetAtomWithIdx(c).SetNumExplicitHs(4 - len(neighbors))
        graph.GetAtomWithIdx(c).SetNoImplicit(True)
        graph.RemoveAtom(oxygen)
    elif name == "LiAlH4 amide reduction" and key == "LiAlH4":
        mechanism = "hydride reduction"
        c, n = _site(row, 1), _site(row, 2)
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3;$(C-[#6])](=O)[NX3]"))
        oxygen = next((j for i, j, k in matches if (i, k) == (c, n)), None)
        if oxygen is None:
            return None, mechanism, "Expected an amide carbonyl and its original nitrogen."
        graph.GetAtomWithIdx(c).SetNumExplicitHs(2)
        graph.GetAtomWithIdx(c).SetNoImplicit(True)
        graph.RemoveAtom(oxygen)
    elif name in ("Grignard addition", "organolithium addition") and len(inputs) == 2:
        mechanism = "carbonyl addition"
        partner = inputs[1]
        pattern = {"Grignard": "[#6]-[Mg]-[Cl,Br,I]", "RLi": "[#6]-[Li]"}.get(key)
        if not pattern:
            return None
        donors = partner.GetSubstructMatches(Chem.MolFromSmarts(pattern))
        i, j = _site(row, 1), _site(row, 2)
        if (len(donors) != 1 or donors[0][0] != _site(row, 3, 1)
                or (i, j) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))):
            return None
        donor, *leaving = donors[0]
        offset = mol.GetNumAtoms()
        graph.InsertMol(partner)
        graph.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.SINGLE)
        graph.AddBond(i, offset + donor, Chem.BondType.SINGLE)
        if "donor_face" in row.changes:
            face = row.changes["donor_face"]
            if face not in (1, 2):
                return None, mechanism, "Invalid carbonyl addition face."
            graph.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[face])
        for index in sorted(leaving, reverse=True):
            graph.RemoveAtom(offset + index)
    else:
        return None
    if Chem.SanitizeMol(graph, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    if mechanism == "carbonyl addition" and "donor_face" in row.changes:
        return graph, mechanism, "Rebuilt carbonyl addition with the selected local face; no preference implied."
    return graph, mechanism, "Net connectivity and mechanism label only."


def _compatibility(row, inputs, key, solvent):
    from . import _alkylate_reduce
    if key == _alkylate_reduce._KEY:
        from ._medium import _medium
        if (_medium(solvent).protic or len(inputs) != 2
                or any(m.HasSubstructMatch(Chem.MolFromSmarts("[O,N,S;!H0]")) for m in inputs)):
            return "fail", "Proton transfer can prevent alkylation before the scheduled workup."
        if inputs[1].HasSubstructMatch(Chem.MolFromSmarts("[CH2]([Br,I])-[C;D4]")):
            return "fail", "Crowded primary electrophile: backside displacement is unsupported."
        return "partial", "Assumes dry enolization and neutral isolation before hydride addition."
    if key == "PBr3":
        from ._medium import _medium
        if _medium(solvent).protic:
            return "fail", "Protic solvent competes for the phosphorus reagent."
        return "partial", "Assumes dry activation; backside access and competing elimination depend on geometry."
    if key == "NaNH2 then alkyl halide":
        center = inputs[1].GetAtomWithIdx(row.sites[3][1])
        if sum(n.GetAtomicNum() == 6 for n in center.GetNeighbors()) > 1:
            return "fail", "Secondary or tertiary partner: elimination can compete strongly."
        return "partial", "Methyl or primary partner; assumes deprotonation before exposure to the electrophile."
    if key in ("Grignard", "RMgX then aqueous workup (epoxide)", "RLi", "LiAlH4"):
        if any(m.HasSubstructMatch(Chem.MolFromSmarts("[O,N,S;!H0]")) for m in inputs):
            return "caution", "Protic input may consume reagent before addition."
        if solvent.strip().lower() in {"water", "h2o", "aqueous", "meoh", "etoh", "methanol", "ethanol"}:
            return "caution", "Protic medium may quench reagent; check workup timing."
        return "partial", "No common protic input detected; dryness and workup unknown."
    if row.mechanism == "SN2":
        for center, _ in inputs[0].GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[Cl,Br,I]")):
            if center == _site(row, 1):
                atom = inputs[0].GetAtomWithIdx(center)
                if sum(n.GetAtomicNum() == 6 for n in atom.GetNeighbors()) == 3:
                    return "fail", "Tertiary carbon blocks ordinary backside attack."
                return "partial", "Nontertiary halide; other steric and medium effects unresolved."
    return "unknown", "No applicable compatibility screen."


def _net_checks(evidence, key, mol, actual):
    delta = dict(_NET[key])
    q = delta.pop("charge", 0)
    evidence.update(expected_atom_delta=delta, expected_charge_delta=q, expected_isotope_delta={})
    for field, result in (
        ("atoms", evidence["atom_delta"] == delta),
        ("charge", evidence["charge_delta"] == q),
        ("isotopes", not evidence["isotope_delta"]),
        ("skeleton", _key(mol, True) == _key(actual, True)),
    ):
        evidence[field] = "pass" if result else "fail"
    evidence["notes"].append("Single-conversion inventory and carbon adjacency only.")


def _net_supported(key, template):
    if key == "KI":
        return template == "diazonium iodination"
    if key in ("HCl", "HBr"):
        # Shifted, rearranged and solvent-capture paths can change the skeleton or inventory.
        return template in ("HCl addition", "alkene hydrohalogenation")
    return key in _NET


def _benzene_localization(before, after, delta, expected):
    """Accept only a complete alternating Kekulé correction on one carbon six-ring."""
    residual = delta.copy()
    residual.subtract(expected)
    edges = {point: value for point, value in residual.items() if value}
    if len(edges) != 6 or any(not isinstance(edge, tuple) or abs(v) != 1 for edge, v in edges.items()):
        return False
    # Aromatic order 1.5 vs localized 1 or 2 differs by one electron
    # per bond. Each carbon must gain one and lose one, with no other
    # atom, charge, lone-pair or external bond discrepancy.
    for aromatic, localized in ((before, after), (after, before)):
        signs = {}
        for (a, b), value in edges.items():
            bond = aromatic.GetBondBetweenAtoms(a, b)
            other = localized.GetBondBetweenAtoms(a, b)
            if (bond is None or bond.GetBondType() != Chem.BondType.AROMATIC
                    or other is None or other.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE)):
                break
            for i in (a, b):
                signs.setdefault(i, []).append(value)
        else:
            if len(signs) == 6 and all(sorted(values) == [-1, 1] and
                                       aromatic.GetAtomWithIdx(i).GetAtomicNum() == 6
                                       for i, values in signs.items()):
                return True
    return False


def _electron_check(before, moves, after, electrons=2):
    """Compare arrow totals with independently counted bond and nonbonding electrons."""
    def ledger(mol):
        values = Counter()
        for atom in mol.GetAtoms():
            i = atom.GetIdx()
            # Constant valence-electron terms cancel between snapshots.
            values[i] = -atom.GetFormalCharge() - atom.GetTotalNumHs()
        for bond in mol.GetBonds():
            a, b = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            order = bond.GetBondTypeAsDouble()
            values[a, b] = 2 * order
            values[a] -= order
            values[b] -= order
        return values

    def identities(mol):
        return [(a.GetAtomicNum(), a.GetIsotope(), a.GetTotalNumHs()) for a in mol.GetAtoms()]

    if identities(before) != identities(after):
        return "unknown"
    delta = ledger(after)
    delta.subtract(ledger(before))
    expected = Counter()
    for source, target, _ in moves:
        for point, count in ((source, -electrons), (target, electrons)):
            expected[tuple(sorted(point)) if isinstance(point, tuple) else point] += count
    if delta == expected:
        return "pass"
    if any(b.GetIsAromatic() for m in (before, after) for b in m.GetBonds()
           if delta[tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))]):
        if electrons == 2 and _benzene_localization(before, after, delta, expected):
            return "pass"
        return "unknown"
    return "fail"


def _verify(report, inputs):
    """One JSON-ready evidence record per candidate in display order, without mutating the report."""
    before, labels, charge = _inventory(inputs)
    results = []
    for path, row in enumerate(report["candidates"].itertuples(), 1):
        evidence = dict.fromkeys(("atoms", "charge", "isotopes", "skeleton", "stereo",
                                  "mechanism", "compatibility"), "unknown")
        evidence.update(path=path, status="partial", electron_replay="not checked", notes=[])
        results.append(evidence)
        products = [Chem.MolFromSmiles(s) if isinstance(s, str) and s.strip() else None
                    for s in row.products]
        if not products or any(m is None or not m.GetNumAtoms() for m in products):
            evidence.update(status="fail", notes=["Missing or invalid product structure."])
            continue
        after, isotopes, net = _inventory(products)
        if "net_inputs" in row.changes or "acyl_exchange" in row.changes:
            parser = Chem.SmilesParserParams()
            parser.removeHs = False
            reagents = Chem.MolFromSmiles(row.changes.get("net_inputs", ""), parser)
            extras = [Chem.MolFromSmiles(s) for s in row.changes["coproducts"]]
            ok = (reagents is not None and all(m is not None for m in extras)
                  and _inventory([*inputs, reagents]) == _inventory([*products, *extras]))
            evidence["net_balance"] = "pass" if ok else "fail"
        evidence.update(atom_delta=_delta(before, after), isotope_delta=_delta(labels, isotopes),
                        charge_delta=net - charge)
        sites = [site for m in products for site in _stereo_sites(m)]
        evidence["unassigned"] = sum(s.specified != Chem.StereoSpecified.Specified for s in sites)
        key = report["reagent"]
        evidence["compatibility"], note = _compatibility(row, inputs, key, report.get("resolved_solvent") or "")
        evidence["notes"].append(note)
        actual = products[0]
        for other in products[1:]:
            actual = Chem.CombineMols(actual, other)
        expected = _expect(row, inputs, key, report.get("resolved_solvent") or "")
        if expected is None:
            if len(inputs) == 1 and not labels and _net_supported(key, row.template):
                _net_checks(evidence, key, inputs[0], actual)
            else:
                evidence["notes"].append("Observed input-to-product differences only; no endpoint model.")
                evidence["status"] = "unknown"
            if "fail" in evidence.values():
                evidence["status"] = "fail"
            continue
        target, mechanism, note = expected
        evidence["notes"].append(note)
        if target is None:
            evidence.update(mechanism="fail", status="fail")
            continue
        counts, masses, q = _inventory([target])
        evidence.update(expected_atom_delta=_delta(before, counts), expected_isotope_delta=_delta(labels, masses),
                        expected_charge_delta=q - charge)
        connectivity = _key(actual) == _key(target)
        isotope_match = masses == isotopes
        if masses and isotope_match and connectivity and counts == after and q == net:
            isotope_match = _isotope_key(actual) == _isotope_key(target)
            evidence["isotope_positions"] = "pass" if isotope_match else "fail"
            if not isotope_match:
                evidence["notes"].append("Isotope counts agree but label positions differ from the expected endpoint.")
        for field, matches in (
            ("atoms", counts == after), ("charge", q == net), ("isotopes", masses == isotopes),
            ("skeleton", _key(actual, True) == _key(target, True)),
            ("mechanism", mechanism == row.mechanism and connectivity and isotope_match),
        ):
            evidence[field] = "pass" if matches else "fail"
        if not connectivity:
            evidence["notes"].append("Heavy-atom graph differs from the expected net edit.")
        if connectivity and counts == after and isotope_match and q == net:
            required = _stereo_sites(target)
            specified = [s for s in required if s.specified == Chem.StereoSpecified.Specified]
            if specified and (mechanism != "carbonyl addition" or "donor_face" in row.changes):
                if not actual.HasSubstructMatch(target, useChirality=True):
                    evidence["stereo"] = "fail"
                    evidence["notes"].append("Required spatial configuration missing or contradicted.")
                elif len(specified) == len(required):
                    evidence["stereo"] = "pass"
                else:
                    evidence["stereo"] = "partial"
            elif not sites and not required:
                evidence["stereo"] = "not applicable"
            if (key == "secondary amine/H+" and row.template == "enamine formation"
                    and evidence["stereo"] != "fail"
                    and sum(b.GetBondType() == Chem.BondType.DOUBLE for b in target.GetBonds()) == 1
                    and any(s.type == Chem.StereoType.Bond_Double for s in required)):
                # The independently reconstructed graph determines whether E/Z
                # exists. Either orientation is admissible, never a preference.
                defined = any(s.type == Chem.StereoType.Bond_Double
                              and s.specified == Chem.StereoSpecified.Specified for s in sites)
                evidence["stereo"] = ("fail" if not defined else
                                      "pass" if len(specified) + 1 == len(required) else "partial")
                evidence["notes"].append("Either E or Z is possible; specify the new C=C geometry.")
            if row.template == "CBS ketone reduction" and row.rank in {"favored", "alternative"}:
                # Direct orientation check in the O, conjugated, alkyl, H order.
                # This checks the catalyst mnemonic, not experimental selectivity.
                tag = "@@" if ("(S)" in key) == (row.rank == "favored") else "@"
                query = Chem.MolFromSmarts(f"[OH][C{tag}H]([c,CX3])[CH2,CH3]")
                matched = actual.HasSubstructMatch(query, useChirality=True)
                evidence["stereo"] = "pass" if matched else "fail"
                evidence["notes"].append("CBS relative face checked against the steric model.")
        if "fail" in evidence.values():
            evidence["status"] = "fail"
    return results
