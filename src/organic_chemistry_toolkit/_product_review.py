"""Independent checks on reported products, not on template match scores."""

from collections import Counter

from rdkit import Chem

from .composition import _counts, _format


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
}


def _delta(mol, rx):
    if rx == "aromatic bromination":
        return Counter(Br=1, H=-1)
    if rx == "Grignard D2O quench":
        halides = [a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in (17, 35, 53)]
        if len(halides) == 1:
            return Counter({"Mg": -1, halides[0]: -1, "H": 1})
    if rx == "alcohol mesylation":
        return Counter(C=1, H=2, S=1, O=2)
    if rx == "Diels-Alder":
        return Counter()
    if rx == "complete ester saponification":
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2][#6]"))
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
    if rx in {"five-membered thiolate closure", "dehydrohalogenation", "halide to azide"}:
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


def _inversion(mol, product, row):
    """Compare local parity in the same ligand order; CIP priorities can change."""
    if row["template"] not in {"halide to azide", "five-membered thiolate closure", "dimethylammonium displacement"}:
        return None
    site = row["sites"][5 if row["template"] == "five-membered thiolate closure" else 1]
    before = mol.GetAtomWithIdx(site[1])
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    if before.GetChiralTag() not in tags:
        return None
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


def _review(mol, rows, hint, reagent="", medium=""):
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
        if reagent == "PBr3 then Mg then carbonyl":
            delta = Counter(O=-1)  # the initial alcohol O leaves; the carbonyl O remains
        elif reagent == "primary amine/H+" and rx == "imine formation":
            delta = Counter(O=-1, H=-2)
        checks = ["Parsed product structures"]
        errors = []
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
        if delta is not None:
            expected = counts.copy()
            expected.update(delta)
            if expected != actual:
                errors.append("unexpected change in atom counts")
            # The first amination event reports the cation without its halide.
            if charge + int(rx == "dimethylammonium displacement") != sum(Chem.GetFormalCharge(p) for p in products):
                errors.append("unexpected net charge change")
            if not errors:
                checks.append("net atom and charge changes match")
            if reagent == "PBr3 then Mg then carbonyl":
                chain, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH2][OH]"))
                carbonyl, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("C=O"))
                joined = Chem.RWMol(mol)
                joined.AddBond(chain, carbonyl, Chem.BondType.SINGLE)
                if len(products) != 1 or _skeleton(joined) != _skeleton(products[0]):
                    errors.append("unexpected carbon skeleton after carbonyl addition")
                else:
                    checks.append("both carbon skeletons joined at the former alcohol and carbonyl carbons")
            elif rx != "Diels-Alder" and not delta["C"] and not rx.endswith(("methyl shift", "ethyl shift")):
                if skeleton is None:
                    skeleton = _skeleton(mol)
                carbon_parts = sorted(part for p in products for part in _skeleton(p).split(".") if part)
                if carbon_parts != sorted(skeleton.split(".")):
                    errors.append("unexpected carbon skeleton change")
                else:
                    checks.append("carbon skeleton retained")
        else:
            checks.append("net balance not checked for this transformation")
        inverted = _inversion(mol, products[0], row)
        if inverted is False:
            errors.append("expected spatial inversion was not confirmed")
        elif inverted:
            checks.append("backside inversion confirmed from mapped neighbors")
        unspecified = sum(s.specified == Chem.StereoSpecified.Unspecified
                          for p in products for s in Chem.FindPotentialStereo(p))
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
