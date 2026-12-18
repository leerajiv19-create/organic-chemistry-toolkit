"""Bounded endpoint checks independent of predictor templates, origins and verdicts."""

from collections import Counter

from rdkit import Chem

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
    "PCC": {"H": -2}, "Swern": {"H": -2}, "DMP": {"H": -2}, "MnO2": {"H": -2},
    "NaOCl/AcOH": {"H": -2}, "Lindlar": {"H": 2}, "Na/NH3": {"H": 2},
    "HCl": {"H": 1, "Cl": 1}, "HBr": {"H": 1, "Br": 1}, "HBr/ROOR": {"H": 1, "Br": 1},
    "BH3": {"H": 2, "O": 1}, "OsO4": {"H": 2, "O": 2},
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


def _expect(row, inputs, key):
    """Return an expected endpoint, mechanism label and scope; None means outside scope."""
    if "alcohol_shift" in row.changes:
        from ._alcohol_shift import _endpoint
        return _endpoint(row, inputs[0], key)
    if "tertiary_capture" in row.changes:
        from ._tertiary_capture import _endpoint
        return _endpoint(row, inputs[0], key)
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
        invalid = None, "", "Expected the donor at the beta carbon of an enone."
        if len(inputs) != 2 or key not in {"Gilman then H3O+", "aza-Michael"}:
            return invalid
        mol, donor = inputs
        beta, alpha, c, o = (_site(row, i) for i in range(1, 5))
        index = _site(row, 5, 1)
        if ((beta, alpha, c, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C-C=O"))
                or index is None or not 0 <= index < donor.GetNumAtoms()):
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
    if "acyl_exchange" in row.changes:
        # Independent net edit, without executing the proposed electron path.
        mol = inputs[0]
        graph = Chem.RWMol(mol)
        name = row.template
        c, o, x = row.changes["acyl_exchange"]
        invalid = None, "", "Incorrect acyl site, leaving group or reagent."
        if ((c, o, x) != tuple(_site(row, i) for i in (1, 2, 3))
                or (c, o, x) not in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)!@[O,N,Cl]"))):
            return invalid
        leaving = mol.GetAtomWithIdx(x).GetSymbol()
        expected_name = {
            ("H2O/H+", "Cl"): "acid chloride hydrolysis",
            ("H2O/H+", "O"): "ester hydrolysis",
            ("H2O/H+", "N"): "amide hydrolysis",
            ("NaOAc", "Cl"): "acetate acylation",
            ("acyl chloride + nucleophile", "O"): "ester aminolysis",
        }.get((key, leaving))
        if name != expected_name:
            return invalid
        if name == "ester aminolysis":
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
        graph.InsertMol(donor)
        graph.GetAtomWithIdx(mol.GetNumAtoms() + index).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(mol.GetNumAtoms() + index).SetNoImplicit(False)
        graph.AddBond(c, mol.GetNumAtoms() + index, Chem.BondType.SINGLE)
        parts = Chem.GetMolFrags(graph)
        keep = next(part for part in parts if c in part)
        target = Chem.MolFromSmiles(Chem.MolFragmentToSmiles(graph, atomsToUse=keep))
        return target, "nucleophilic acyl substitution", "Checked replacement at the original acyl carbon."
    return _other_endpoint(row, inputs, key)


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


def _other_endpoint(row, inputs, key):
    mol = inputs[0]
    graph = Chem.RWMol(mol)
    name = row.template
    if "allylic_path" in row.changes:
        return _allylic_endpoint(row, mol, key)
    if key == "Ag2CO3 on Celite" and name in {"oxidative lactonization", "Fetizon alcohol oxidation"}:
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
    elif key == "MeOH/H+":
        mechanism = "acid-catalyzed alcohol addition"
        c = _site(row, 1)
        queries = {"methyl ester formation": "C(=O)[OH]",
                   "aldehyde dimethyl acetal formation": "[CH](=O)[#6]",
                   "ketone dimethyl ketal formation": "C(=O)([#6])[#6]"}
        if name not in queries:
            return None
        match = next((s for s in mol.GetSubstructMatches(Chem.MolFromSmarts(queries[name]))
                      if s[0] == c), None)
        if not match:
            return None, mechanism, "Expected the specified carbonyl at this site."
        if name == "methyl ester formation":
            graph.RemoveAtom(match[2])
            c -= int(match[2] < c)
            count = 1
        else:
            graph.RemoveAtom(match[1])
            c -= int(match[1] < c)
            count = 2
        for _ in range(count):
            oxygen = graph.AddAtom(Chem.Atom(8))
            graph.AddBond(c, oxygen, Chem.BondType.SINGLE)
            graph.AddBond(oxygen, graph.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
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
    elif (key, name) in {("HCl", "HCl addition"), ("HBr", "alkene hydrohalogenation")} and (
            mol.HasSubstructMatch(Chem.MolFromSmarts("C=C-C=C"))
            or mol.HasSubstructMatch(Chem.MolFromSmarts("[CH]=[CH]-[CH;X4]"))):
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
    elif name.startswith("halide to ") or name == "dehydrohalogenation":
        elimination = name == "dehydrohalogenation"
        mechanism = "SN2"
        if elimination:
            mechanism = "E1" if key in {"EtOH", "MeOH", "H2O"} else "E2"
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
    elif key == "Jones" and name.startswith("Jones "):
        mechanism = "oxidation"
        c, o = _site(row, 1), _site(row, 2)
        pattern = {"Jones primary alcohol oxidation": "[CH2][OH]",
                   "Jones secondary alcohol oxidation": "[CH][OH]",
                   "Jones aldehyde oxidation": "[CH]=O"}.get(name)
        if not pattern or (c, o) not in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)):
            return None, mechanism, "Expected an oxidizable carbon at the indicated site."
        for i in (c, o):
            atom = graph.GetAtomWithIdx(i)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
        if name != "Jones secondary alcohol oxidation":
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
    elif name in {"lactone hydrolysis", "lactam hydrolysis", "LiAlH4 lactone reduction",
                  "ester hydrolysis", "amide hydrolysis"}:
        reduction = name == "LiAlH4 lactone reduction"
        mechanism = "hydride reduction" if reduction else name
        c, o, leaving = (_site(row, i) for i in (1, 2, 3))
        element = "N" if name in {"lactam hydrolysis", "amide hydrolysis"} else "O"
        bond = "@" if reduction or name.startswith("lact") else "!@"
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
    elif name == "polyene hydrogenation" and key in {"H2/Pd-C", "H2/Pd-C (excess)"}:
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
        for index in sorted(leaving, reverse=True):
            graph.RemoveAtom(offset + index)
    elif key in {"NaBH4", "NaBH4 (excess)", "LiAlH4"} and name in {
            "NaBH4 aldehyde reduction", "NaBH4 ketone reduction", "polycarbonyl reduction",
            "LiAlH4 aldehyde reduction", "LiAlH4 ketone reduction"}:
        mechanism = "hydride reduction" if key == "LiAlH4" else "hydride addition"
        # Classify the neighbours independently of the predictor's chosen sites.
        active = {}
        for i, j in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O")):
            neighbors = [a.GetAtomicNum() for a in mol.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() != j]
            if neighbors in ([6], [6, 6]):
                active[i, j] = "aldehyde" if len(neighbors) == 1 else "ketone"
        if name == "polycarbonyl reduction":
            mechanism = name
            selected = set(active)
        else:
            index = 1 if "aldehyde" in name else 2
            selected = {(_site(row, index), _site(row, index+1))}
            if active.get(next(iter(selected))) != name.split()[1]:
                return None, mechanism, "The indicated site is not the stated type of carbonyl."
        if not selected or (key == "NaBH4 (excess)" and selected != set(active)):
            return None, mechanism, "Incomplete set of aldehyde and ketone sites."
        for i, j in selected:
            graph.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.SINGLE)
            for index in (i, j):
                atom = graph.GetAtomWithIdx(index)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
    else:
        return None
    if Chem.SanitizeMol(graph, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, mechanism, "Net connectivity and mechanism label only."


def _compatibility(row, inputs, key, solvent):
    if key in ("Grignard", "RLi", "LiAlH4"):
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
            reagents = Chem.MolFromSmiles(row.changes.get("net_inputs", ""))
            extras = [Chem.MolFromSmiles(s) for s in row.changes["coproducts"]]
            ok = (reagents is not None and all(m is not None for m in extras)
                  and _inventory([*inputs, reagents]) == _inventory([*products, *extras]))
            evidence["net_balance"] = "pass" if ok else "fail"
        evidence.update(atom_delta=_delta(before, after), isotope_delta=_delta(labels, isotopes),
                        charge_delta=net - charge)
        sites = [site for m in products for site in Chem.FindPotentialStereo(m)]
        evidence["unassigned"] = sum(s.specified != Chem.StereoSpecified.Specified for s in sites)
        key = report["reagent"]
        evidence["compatibility"], note = _compatibility(row, inputs, key, report.get("resolved_solvent") or "")
        evidence["notes"].append(note)
        actual = products[0]
        for other in products[1:]:
            actual = Chem.CombineMols(actual, other)
        expected = _expect(row, inputs, key)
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
        if key == "DCl":
            copies = [Chem.Mol(s) for s in (actual, target)]
            for copy in copies:
                Chem.RemoveStereochemistry(copy)
            connectivity &= Chem.MolToSmiles(copies[0]) == Chem.MolToSmiles(copies[1])
        for field, matches in (
            ("atoms", counts == after), ("charge", q == net), ("isotopes", masses == isotopes),
            ("skeleton", _key(actual, True) == _key(target, True)),
            ("mechanism", mechanism == row.mechanism and connectivity),
        ):
            evidence[field] = "pass" if matches else "fail"
        if not connectivity:
            evidence["notes"].append("Heavy-atom graph differs from the expected net edit.")
        if connectivity and counts == after and masses == isotopes and q == net:
            required = Chem.FindPotentialStereo(target)
            specified = [s for s in required if s.specified == Chem.StereoSpecified.Specified]
            if specified and mechanism != "carbonyl addition":
                if not actual.HasSubstructMatch(target, useChirality=True):
                    evidence["stereo"] = "fail"
                    evidence["notes"].append("Required spatial configuration missing or contradicted.")
                elif len(specified) == len(required):
                    evidence["stereo"] = "pass"
                else:
                    evidence["stereo"] = "partial"
            elif not sites and not required:
                evidence["stereo"] = "not applicable"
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
