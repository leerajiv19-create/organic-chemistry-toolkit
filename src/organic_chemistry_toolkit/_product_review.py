"""Independent checks on reported products, not on template match scores."""

from collections import Counter

from rdkit import Chem

from .composition import _counts, _format
from ._advanced_families import _S_OXYGENS
from ._pair_paths import _ATTACK, _LOSS
from ._stereo_analysis import _stereo_sites


def _formula(value):
    if not isinstance(value, str):
        raise ValueError("Use a plain product formula such as C5H9BrO.")
    text = value.strip().translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
    return _format(_counts(text, deuterium=True)) if text else ""


# Net change in the reported organic product, allowing for omitted reagents
# and byproducts. These checks do not imply that the mechanism was replayed.
_ADDITIONS = {
    "alkene hydrogenation": "H2", "alkyne complete hydrogenation": "H4",
    "alkene cyclopropanation": "CH2", "bromination": "Br2", "alkene chlorination": "Cl2",
    "conjugated diene 1,4 bromination": "Br2", "conjugated triene 1,6 bromination": "Br2",
    "conjugated diene 1,4 HCl addition": "HCl", "conjugated diene 1,4 HBr addition": "HBr",
    "alkene bromohydrin formation": "HBrO", "alkene chlorohydrin formation": "HClO",
    "alkene bromomethoxylation": "CH3BrO", "alkene chloromethoxylation": "CH3ClO",
    "epoxidation": "O", "dihydroxylation": "H2O2",
    "alkene hydration": "H2O", "terminal alkene hydroboration": "H2O",
    "internal alkene hydroboration": "H2O", "alkene hydrohalogenation": "HBr",
    "HCl addition": "HCl", "anti-Markovnikov HBr addition": "HBr",
    "alternative radical HBr addition": "HBr", "internal alkyne hydration": "H2O",
    "terminal alkyne hydration": "H2O",
    "lactone hydrolysis": "H2O", "lactam hydrolysis": "H2O",
    "ester hydrolysis": "H2O", "amide hydrolysis": "H2O",
    "LiAlH4 lactone reduction": "H4", "aldehyde dimethyl acetal formation": "C2H6O",
    "ketone dimethyl ketal formation": "C2H6O", "tethered acetal hydrolysis": "H2O",
    "ketone diethyl ketal formation": "C4H10O", "aldehyde diethyl acetal formation": "C4H10O",
}

_RING_HALOGENS = {"aromatic chlorination": "Cl", "aromatic bromination": "Br", "aromatic iodination": "I"}

_DISPLACEMENTS = {
    "halide to alcohol": "OH", "halide to methyl ether": "CH3O",
    "halide to ethyl ether": "C2H5O", "halide to tert-butyl ether": "C4H9O",
    "halide to thiol": "SH", "halide to methyl sulfide": "CH3S",
    "halide to phenyl sulfide": "C6H5S", "halide to acetate": "C2H3O2",
    "halide to nitrile": "CN", "halide to azide": "N3",
    "halide to propyl ether": "C3H7O", "halide to chloride": "Cl",
    "halide to iodide": "I", "halide to bromide": "Br", "halide to ethynyl": "C2H", "halide to amine": "NH2",
}


def _delta(mol, rx):
    if rx.startswith("allylic dehydration"):
        return Counter(H=-2, O=-1)
    if rx in {"direct allylic amination", "shifted allylic amination", "local allylic elimination",
              "conjugated vinylogous elimination", "silver-assisted elimination"}:
        change = Counter(N=1, H=2) if rx.endswith("amination") else Counter(H=-1)
        change[next(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (35, 53))] -= 1
        return change
    if rx in {"oxidative lactonization", "Fetizon alcohol oxidation"}:
        return Counter(H=-4 if rx == "oxidative lactonization" else -2)
    if rx in {"Wilkinson hydrogenation", "CBS ketone reduction"}:
        return Counter(H=2)
    if rx == "alpha debromination":
        return Counter(H=1, Br=-1)
    if rx in {"Cbz removal", "Cbz removal and hydrogenation"}:
        return Counter(C=-8, H=-6 if rx == "Cbz removal" else -4, O=-2)
    if rx == "conjugated diene DCl addition":
        return Counter(H=1, Cl=1)
    if rx in {"acetic acid capture", "acetic acid elimination"}:
        delta = Counter(C=2, H=3, O=2) if rx.endswith("capture") else Counter(H=-1)
        if any(a.GetAtomicNum() == 16 for a in mol.GetAtoms()):
            delta.subtract(Counter(C=7, H=7, S=1, O=3))
        else:
            delta[next(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (35, 53))] = -1
        return delta
    if rx == "aniline diazotization":
        return Counter(N=1, H=-2)
    if rx == "exhaustive alpha bromination":
        return Counter(Br=2, H=-2)
    if rx in _S_OXYGENS:
        return Counter(O=_S_OXYGENS[rx])
    if rx == "Jones primary alcohol oxidation":
        return Counter(O=1, H=-2)
    if rx == "Jones secondary alcohol oxidation":
        return Counter(H=-2)
    if rx == "Jones aldehyde oxidation":
        return Counter(O=1)
    if rx in {"gamma lactonization", "delta lactonization"}:
        return Counter(H=-2, O=-1)
    if rx == "dimethyl acetal hydrolysis":
        return Counter(C=-2, H=-6, O=-1)
    if rx == "diethyl acetal hydrolysis":
        return Counter(C=-4, H=-10, O=-1)
    if rx in {"DMP alcohol oxidation", "Swern alcohol oxidation"}:
        return Counter(H=-2)
    if rx == "intramolecular aldol addition":
        return Counter()
    if rx in {"alcohol dehydration", "amide dehydration", "intramolecular aldol condensation"}:
        return Counter(H=-2, O=-1)
    if rx in {"alcohol to chloride", "acid chloride formation"}:
        return Counter(Cl=1, H=-1, O=-1)
    if rx == "alkene deuteration":
        return Counter(H=2)
    if rx == "dehydrofluorination":
        return Counter(F=-1, H=-1)
    if rx == "reductive ozonolysis":
        return Counter(O=2*len(mol.GetSubstructMatches(Chem.MolFromSmarts("C=C"))))
    if rx == "hot permanganate cleavage":
        counts = [mol.GetAtomWithIdx(i).GetTotalNumHs()
                  for pair in mol.GetSubstructMatches(Chem.MolFromSmarts("C=C")) for i in pair]
        return Counter(O=2*len(counts)-counts.count(0), H=-2*counts.count(2))
    if rx == "polyene hydrogenation":
        return Counter(H=2*len(mol.GetSubstructMatches(Chem.MolFromSmarts("C=C")))
                       + 4*len(mol.GetSubstructMatches(Chem.MolFromSmarts("C#C"))))
    if rx == "carboxylic acid Grignard quench":
        return Counter(H=-1)
    if rx in {"alkyne double HCl addition", "alkyne double HBr addition"}:
        return Counter({"H": 2, rx.split()[2][1:]: 2})
    if rx == "polycarbonyl reduction":
        reducible = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3;!$(C-[!#6])]=O"))
        return Counter(H=2*len(reducible))
    if rx == "polyol oxidation":
        return Counter(H=-2*len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))))
    if rx in _DISPLACEMENTS:
        leaving = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[Cl,Br,I]"))
        if len(leaving) == 1:
            change = Counter(_counts(_DISPLACEMENTS[rx]))
            change[mol.GetAtomWithIdx(leaving[0][1]).GetSymbol()] -= 1
            return change
    if rx in {"NaBH4 ketone reduction", "NaBH4 aldehyde reduction"}:
        return Counter(H=2)
    if rx in {"PCC primary alcohol oxidation", "PCC secondary alcohol oxidation"}:
        return Counter(H=-2)
    if rx in _RING_HALOGENS:
        return Counter({_RING_HALOGENS[rx]: 1, "H": -1})
    if rx == "Grignard D2O quench":
        halides = [a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (17, 35, 53)]
        if len(halides) == 1:
            return Counter({"Mg": -1, halides[0]: -1, "H": 1})
    if rx == "alcohol mesylation":
        return Counter(C=1, H=2, S=1, O=2)
    if rx == "Diels-Alder":
        return Counter()
    if rx in {"complete ester saponification", "acidified ester saponification"}:
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2][#6]"))
        if rx == "acidified ester saponification":
            return Counter(O=len(sites), H=2 * len(sites))
        return Counter(Na=len(sites), O=len(sites), H=len(sites))
    if rx in _ADDITIONS:
        return _counts(_ADDITIONS[rx])
    if rx.endswith("bromoetherification"):
        return Counter(Br=1, H=-1)
    if rx.endswith("cyclic hemiacetal formation"):
        return Counter()
    if rx.startswith("alkene hydration with "):
        return Counter(H=2, O=1)
    if rx.startswith(("HCl addition with ", "HBr addition with ")):
        return _counts(rx.split()[0])
    if rx.startswith("cyclohexyl H") and rx.endswith("addition with hydride shift"):
        return _counts(rx.split()[1])
    if rx in {"dimethylammonium displacement", "aryl Grignard protonation", "halide to nitrile"}:
        leaving = {a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (17, 35, 53)}
        if len(leaving) == 1:
            change = {"dimethylammonium displacement": Counter(C=2, H=7, N=1),
                      "aryl Grignard protonation": Counter(H=1),
                      "halide to nitrile": Counter(C=1, N=1)}[rx]
            change[leaving.pop()] = -1
            return change
    if rx in {"five-membered thiolate closure", "dehydrohalogenation", "halide to azide", "alkoxide ring closure", _LOSS}:
        leaving = [a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (17, 35, 53)]
        if len(leaving) == 1:
            change = Counter(N=3) if rx == "halide to azide" else Counter(H=-1)
            change[leaving[0]] = -1
            return change
    return None


def _skeleton(mol):
    """Carbon adjacency only: changing bond order does not rearrange the chain."""
    graph = Chem.RWMol()
    nodes = {a.GetIdx(): graph.AddAtom(Chem.Atom(6)) for a in mol.GetAtoms() if a.GetAtomicNum() == 6}
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in nodes and j in nodes:
            graph.AddBond(nodes[i], nodes[j], Chem.BondType.SINGLE)
    return Chem.MolToSmiles(graph)


def _inversion(mol, product, row, reagent=""):
    """Compare local parity in the same ligand order; CIP priorities can change."""
    if (row["template"] not in {"five-membered thiolate closure", "dimethylammonium displacement", _ATTACK}
            and not (row.get("mechanism") == "SN2" and row["template"] in _DISPLACEMENTS)
            and row["template"] != "halide to azide"):
        return None
    site = row["sites"][5 if row["template"] == "five-membered thiolate closure" else 1]
    before = mol.GetAtomWithIdx(site[1])
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    if before.GetChiralTag() not in tags:
        return None
    if (before.IsInRing() or row.get("_discovered")) and row["template"] in _DISPLACEMENTS:
        # The two paths around a symmetric ring can be exchanged during
        # canonicalization. Test the entire inverted graph in the original
        # ligand slot, including the configuration of remote substituents.
        from ._independent_review import _DONORS, _replace

        leaving = [a.GetIdx() for a in before.GetNeighbors() if a.GetAtomicNum() in (17, 35, 53)]
        donor = _DONORS.get(reagent)
        if donor and len(leaving) == 1:
            reference = Chem.RWMol(mol)
            _replace(reference, site[1], leaving[0], donor)
            Chem.SanitizeMol(reference)
            retained = Chem.RWMol(reference)
            retained.GetAtomWithIdx(site[1]).InvertChirality()
            if Chem.MolToSmiles(retained) == Chem.MolToSmiles(reference):
                return None
            return Chem.MolToSmiles(reference) == Chem.MolToSmiles(product)
    if not row.get("_origins"):
        return False
    origins = row["_origins"][0]
    if site not in origins or len(origins) != product.GetNumAtoms():
        return False
    after = product.GetAtomWithIdx(origins.index(site))
    old = [n.GetIdx() if n.GetAtomicNum() == 6 else None for n in before.GetNeighbors()]
    new = [origins[n.GetIdx()][1] if n.GetAtomicNum() == 6 and origins[n.GetIdx()] else None
           for n in after.GetNeighbors()]
    if old.count(None) != 1:
        return None
    if set(old) != set(new) or len(old) != len(new):
        return False
    order = [old.index(i) for i in new]
    swaps = sum(a > b for i, a in enumerate(order) for b in order[i+1:])
    if after.GetChiralTag() not in tags and not any(
            s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn == after.GetIdx()
            for s in Chem.FindPotentialStereo(product)):
        return None  # Displacement can also make two ligands identical.
    return after.GetChiralTag() in tags and (before.GetChiralTag() != after.GetChiralTag()) != bool(swaps % 2)


def _source_elements(reagent, medium):
    """Elements available for net incorporation in selected single-step profiles."""
    if reagent in {"HCl", "HBr"} and medium in {"water", "h2o", "aqueous"}:
        return {"H", "O", reagent[1:]}
    if reagent in {"Br2", "Cl2"}:
        available = {reagent[:-1]}
        if medium in {"water", "h2o", "aqueous", "methanol", "meoh", "ch3oh"}:
            available.update({"H", "O"})
        if medium in {"methanol", "meoh", "ch3oh"}:
            available.add("C")
        return available
    if reagent in {"HCl", "HCl (cold)", "HCl (kinetic)", "HCl/FeCl3", "HCl (thermodynamic)"}:
        return {"H", "Cl"}
    if reagent in {"HBr", "HBr/ROOR", "HBr (thermodynamic)"}:
        return {"H", "Br"}
    if reagent == "NaN3":
        return {"N", "H"}  # epoxide opening includes protonation at workup
    return None


def _review(mol, rows, hint, reagent="", medium="", *, partner=None):
    """Keep matched groups intact. A clue is evidence, never a preference."""
    accepted, excluded = [], []
    counts = Counter(a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms())
    charge = Chem.GetFormalCharge(mol)
    skeleton = None
    sources = _source_elements(reagent, medium)
    for row in rows:
        rx = row["template"]
        products = [Chem.MolFromSmiles(s) for s in row["products"]]
        inventories = [Counter(a.GetSymbol() for a in Chem.AddHs(p).GetAtoms()) for p in products]
        neutral = []
        for atoms, p in zip(inventories, products):
            if not Chem.GetFormalCharge(p):
                composition = atoms.copy()
                deuterons = sum(a.GetAtomicNum() == 1 and a.GetIsotope() == 2 for a in p.GetAtoms())
                if deuterons:
                    composition["H"] -= deuterons
                    composition["D"] = deuterons
                neutral.append(_format(composition))
        delta = Counter(O=1) if reagent == "BH3 then PCC" else _delta(mol, rx)
        if "carbonate_ethylation" in row.get("changes", {}):
            delta = Counter(C=2, H=4)
        if "haloform" in row.get("changes", {}):
            delta = Counter(C=-1, O=1, H=-3 if reagent == "I2/NaOH" else -2)
        if "metathesis" in row.get("changes", {}):
            n = len(row["changes"]["metathesis"])
            delta = Counter(C=-2*n, H=-4*n)
        if "metal_addition" in row.get("changes", {}):
            delta = Counter(H=1)
            if partner is not None:
                delta.update(a.GetSymbol() for a in Chem.AddHs(partner).GetAtoms())
            delta[(partner if partner is not None else mol).GetAtomWithIdx(row["sites"][4][1]).GetSymbol()] -= 1
        if rx == "benzylic alcohol bromination":
            delta = Counter(H=-1, O=-1, Br=1)
        if rx == "activated methylene deprotonation":
            delta = Counter(H=-1)
        if rx == "allylic fluoride displacement":
            delta = Counter(F=1)
        if "vinyl_bromide" in row.get("changes", {}):
            delta = Counter(H=1, Br=1)
        if rx in {"hydroxide alkoxide closure", "halohydrin closure"}:
            leaving = mol.GetAtomWithIdx(row["sites"][6][1]).GetSymbol()
            delta = Counter({"H": -1, leaving: -1})
        if rx == "epoxide opening then ether closure":
            delta = Counter(a.GetSymbol() for a in Chem.AddHs(partner).GetAtoms())
            delta.subtract(Li=1, Cl=1)
        if rx == "Claisen condensation":
            delta = counts.copy()
            carbons = 1 if reagent.startswith("NaOMe") else 2
            delta.subtract(C=carbons, H=2*carbons+2, O=1)
        if rx == "exhaustive N-alkylation":
            hydrogens = next(a.GetTotalNumHs() for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
            carbons = (hydrogens + 1) * (2 if reagent.startswith("EtBr") else 1)
            delta = Counter(C=carbons, H=2*carbons+1)
        if (rx == "enolate alkylation" or "williamson" in row.get("changes", {})) and partner is not None:
            delta = Counter(a.GetSymbol() for a in Chem.AddHs(partner).GetAtoms())
            delta.subtract(H=1, Br=delta["Br"], I=delta["I"])
        if rx == _ATTACK:
            delta = Counter(a.GetSymbol() for a in Chem.AddHs(partner).GetAtoms())
            delta[next(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (17, 35, 53))] -= 1
        if reagent == "PBr3 then Mg then carbonyl":
            delta = Counter(O=-1)  # the initial alcohol O leaves; the carbonyl O remains
        elif reagent == "primary amine/H+" and rx == "imine formation":
            delta = Counter(O=-1, H=-2)
        checks = ["Parsed product structures"]
        errors = []
        if not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()) and any(
                a.GetNumRadicalElectrons() for p in products for a in p.GetAtoms()):
            errors.append("unexpected radical in a closed-shell product")
        if rx == "alkene deuteration":
            if len(products) != 1 or not products[0].HasSubstructMatch(Chem.MolFromSmarts("[2H]-C-C-[2H]")):
                errors.append("expected one D at each end of the reduced double bond")
            else:
                checks.append("adjacent carbon-bound deuterium labels confirmed")
        if reagent == "DCl" and sum(a.GetIsotope() == 2 and a.GetAtomicNum() == 1
                                     for p in products for a in p.GetAtoms()) != 1:
            errors.append("expected one added deuterium")
        if reagent in {"BD3", "D2O"}:
            pattern = "[2H]-[#6]-[#6]-[OH]" if reagent == "BD3" else "[2H]-[#6]"
            if (len(products) != 1 or not products[0].HasSubstructMatch(Chem.MolFromSmarts(pattern))
                    or sum(bool(a.GetIsotope()) for a in products[0].GetAtoms()) != 1):
                errors.append("expected one carbon-bound deuterium in the workup product")
            else:
                checks.append("one carbon-bound D confirmed")
        actual = Counter()
        for atoms in inventories:
            actual.update(atoms)
        if sources is not None:
            unsupported = set(actual - counts) - sources
            if unsupported:
                errors.append("no modeled reagent source for " + ", ".join(sorted(unsupported)))
            else:
                checks.append("added elements consistent with reagent and medium")
        # A declared ledger supersedes template estimates. Count the drawn
        # partner once, plus every additional input, minus ancillary products.
        changes = row.get("changes", {})
        ledger_charge = None
        if "net_inputs" in changes or "acyl_exchange" in changes:
            parser = Chem.SmilesParserParams()
            parser.removeHs = False
            feed = Chem.MolFromSmiles(changes.get("net_inputs", ""), parser)
            extras = [Chem.MolFromSmiles(s, parser) for s in changes["coproducts"]]
            delta, ledger_charge = Counter(), 0
            for sign, species in ((1, [partner, feed] if partner is not None else [feed]), (-1, extras)):
                for item in species:
                    if item is None:
                        errors.append("invalid reagent or coproduct in the net ledger")
                        continue
                    ledger_charge += sign * Chem.GetFormalCharge(item)
                    for atom in Chem.AddHs(item).GetAtoms():
                        delta[atom.GetSymbol()] += sign
        if delta is not None:
            expected = counts.copy()
            expected.update(delta)
            if expected != actual:
                errors.append("unexpected change in atom counts")
            # The first amination event reports the cation without its halide.
            charge_delta = {"aniline diazotization": 1, "dimethylammonium displacement": 1,
                            "acyloxypyridinium formation": 1,
                            "basic nitrile hydrolysis": -1, "carbide monoalkylation": -1,
                            "haloform cleavage": -1 if reagent == "I2/NaOH" else 0,
                            "activated methylene deprotonation": -1,
                            "allylic fluoride displacement": -1,
                            "Hofmann elimination": -1,
                            "diazonium hydrolysis": -1,
                            "phenol deprotonation": -1, "enolate formation": -1,
                            "gamma dienolate formation": -1,
                            "Grignard carboxylation before workup": -1,
                            "sulfur ylide formation": -charge,
                            "exhaustive N-alkylation": 1,
                            "carboxylic acid Grignard quench": -1}.get(rx, 0)
            if ledger_charge is not None:
                charge_delta = ledger_charge
            if charge + charge_delta != sum(Chem.GetFormalCharge(p) for p in products):
                errors.append("unexpected net charge change")
            if not errors:
                checks.append("net atom and charge changes match")
            if rx in {"retro-aldol cleavage", "malonic acid derivative decarboxylation"}:
                split = Chem.RWMol(mol)
                cut = (3, 4) if rx == "retro-aldol cleavage" else (1, 5)
                split.RemoveBond(*(row["sites"][i][1] for i in cut))
                if len(products) != 2 or sorted(_skeleton(split).split(".")) != sorted(map(_skeleton, products)):
                    errors.append(f"unexpected {rx} fragments")
                else:
                    checks.append("both carbon skeletons recovered after C–C cleavage")
            elif rx.startswith("intramolecular aldol"):
                joined = Chem.RWMol(mol)
                a, b = (row["sites"][i][1] for i in (1, 4))
                joined.AddBond(a, b, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected aldol ring connectivity")
                else:
                    checks.append("carbon skeleton closed at the reported alpha and carbonyl sites")
            elif reagent == "PBr3 then Mg then carbonyl":
                chain, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH2][OH]"))
                carbonyl, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("C=O"))
                joined = Chem.RWMol(mol)
                joined.AddBond(chain, carbonyl, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected carbon skeleton after carbonyl addition")
                else:
                    checks.append("both carbon skeletons joined at the former alcohol and carbonyl carbons")
            elif "tethered_acylation" in row.get("changes", {}):
                acyl, _, _, _, attack = row["changes"]["tethered_acylation"]
                joined = Chem.RWMol(mol)
                joined.AddBond(acyl, attack, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected aromatic acylation connectivity")
                else:
                    checks.append("ring closed between the reported aromatic and acyl carbons")
            elif "dehydration_sites" in row.get("changes", {}):
                c, _, center, _, migrating = row["changes"]["dehydration_sites"]
                expected = Chem.RWMol(mol)
                if migrating is not None:
                    expected.RemoveBond(center, migrating)
                    expected.AddBond(c, migrating, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(expected) != _skeleton(products[0]):
                    errors.append("unexpected skeleton after alcohol dehydration")
                else:
                    checks.append("carbon connectivity matches the stated dehydration path")
            elif "ketal_workup" in row.get("changes", {}):
                # An ethyl donor exactly offsets the two departing glycol carbons.
                # Equal carbon counts therefore do not imply a conserved skeleton.
                joined = Chem.RWMol(Chem.CombineMols(mol, partner))
                joined.AddBond(row["sites"][1][1], mol.GetNumAtoms() + row["sites"][8][1], Chem.BondType.SINGLE)
                if row["changes"]["ketal_workup"] == "hydrolyzed":
                    for i in sorted((row["sites"][5][1], row["sites"][6][1]), reverse=True):
                        joined.RemoveAtom(i)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected donor or ketal carbon connectivity")
                else:
                    checks.append("donor joins the free carbonyl; ketal carbons match the workup")
            elif "anion_closure" in row.get("changes", {}):
                joined = Chem.RWMol(mol)
                joined.AddBond(row["sites"][1][1], row["sites"][5][1], Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected pentadienyl closure connectivity")
                else:
                    checks.append("terminal pentadienyl carbons joined")
            elif "cation_shift" in changes and rx == "alkyl shift":
                migrated = Chem.RWMol(mol)
                i, j, k = (row["sites"][n][1] for n in (1, 2, 3))
                migrated.RemoveBond(j, k)
                migrated.AddBond(i, k, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(migrated) != _skeleton(products[0]):
                    errors.append("unexpected carbon skeleton after alkyl shift")
            elif (not {"metal_addition", "acyl_exchange", "diol_migration", "dienone", "thermal_roles"}.intersection(
                    row.get("changes", {})) and
                  rx not in {"Diels-Alder", "reductive ozonolysis", "hot permanganate cleavage"} and not delta["C"]
                  and not rx.endswith(("methyl shift", "ethyl shift"))):
                if skeleton is None:
                    skeleton = _skeleton(mol)
                carbon_parts = sorted(part for p in products for part in _skeleton(p).split(".") if part)
                if carbon_parts != sorted(skeleton.split(".")):
                    errors.append("unexpected carbon skeleton change")
                else:
                    checks.append("carbon skeleton retained")
        else:
            checks.append("net balance not checked for this transformation")
        inverted = _inversion(mol, products[0], row, reagent)
        if inverted is False:
            errors.append("expected spatial inversion was not confirmed")
        elif inverted:
            checks.append("backside inversion confirmed from mapped neighbors")
        unspecified = sum(s.specified == Chem.StereoSpecified.Unspecified
                          for p in products for s in _stereo_sites(p))
        if unspecified:
            checks.append(f"{unspecified} potential stereo site(s) unspecified")
        if errors:
            excluded.append(dict(products=row["products"], template=rx, reason="; ".join(errors), kind="review"))
        elif hint and hint not in neutral:
            excluded.append(dict(products=row["products"], template=rx, kind="formula",
                                 reason=f"No neutral product matches {hint}. Observed: " + ", ".join(row["formula"])))
        else:
            if hint:
                checks.append(f"neutral product matches {hint}")
            row["verification"] = "; ".join(checks) + "."
            accepted.append(row)
    return accepted, excluded
