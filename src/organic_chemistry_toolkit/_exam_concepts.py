"""Short, offline explanations for explicit structures in the problem workspace."""

from rdkit import Chem

from .acidity import basic_sites, compare_acidity
from .core import aromaticity
from .naming import _structure_mol, structure_name


def _carbon_classes(mol):
    groups = {key: [] for key in ("no carbon neighbors", "primary", "secondary", "tertiary", "quaternary")}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 6:
            degree = sum(n.GetAtomicNum() == 6 for n in atom.GetNeighbors())
            groups[list(groups)[degree]].append(atom.GetIdx())
    return ("Count distinct directly attached carbons, including ring closures. "
            "Ignore hydrogens and heteroatoms. " + "; ".join(
                f"{name}: {len(indices)}" + (f" (atoms {', '.join(map(str, indices))})" if indices else "")
                for name, indices in groups.items()))


def _hybridization(mol):
    # Use the same RDKit assignments as core.hybridization without rendering an image.
    geometry = {"SP": "linear", "SP2": "trigonal planar", "SP3": "tetrahedral"}
    sites = []
    for atom in mol.GetAtoms():
        state = str(atom.GetHybridization())
        label = f"{state.lower()} ({geometry[state]})" if state in geometry else "unassigned here"
        sites.append(f"{atom.GetSymbol()}{atom.GetIdx()}: {label}")
    return ("; ".join(sites) + ". These are ideal orbital arrangements, not molecular shapes. "
            "For carbon, a triple bond or two double bonds need two unhybridized p orbitals "
            "(sp); one double bond needs one (sp2). A lone pair can also occupy a p orbital "
            "to overlap with a neighboring pi bond, as on an amide nitrogen.")


def _resonance(mol):
    from ._resonance_reasoning import _resonance_reasoning
    result = _resonance_reasoning(mol)
    if result:
        return result[0]
    start = "Resonance contributors keep the atoms and net charge fixed. Move electrons, not H atoms. "
    for pattern, group in (("[O-]-[CX3]=O", "carboxylate"), ("[O-]-[N+]=O", "nitro"),
                           ("[N;X3;+0]-[CX3]=O", "amide"), ("[O;X2;+0]-[CX3]=O", "acyl oxygen")):
        match = mol.GetSubstructMatch(Chem.MolFromSmarts(pattern))
        if match:
            donor, center, oxygen = match
            effect = ("The negative charge shifts between the two oxygens."
                      if group in ("carboxylate", "nitro") else
                      "The donor becomes positive and the oxygen negative. This helps explain "
                      "partial double-bond character and restricted rotation.")
            return (start + f"For the {group}, use a lone pair on atom {donor} to make a pi bond "
                    f"to atom {center} while moving the {center}={oxygen} pi pair onto oxygen "
                    f"{oxygen}. " + effect)
    if any(a.GetIsAromatic() for a in mol.GetAtoms()):
        return start + ("The aromatic ring has overlapping p orbitals. Its pi electrons are "
                        "shared around the ring rather than confined to alternating bonds.")
    match = mol.GetSubstructMatch(Chem.MolFromSmarts("[C-,C+]-C=C"))
    if match:
        a, b, c = match
        move = (f"Move the {b}={c} pi pair to form {a}={b}."
                if mol.GetAtomWithIdx(a).GetFormalCharge() > 0 else
                f"Use the lone pair on {a} to form {a}={b} and move the {b}={c} pi pair onto {c}.")
        return start + f"Allylic charge: {move} The charge shifts to atom {c}."
    if any(b.GetIsConjugated() for b in mol.GetBonds()):
        return start + "Conjugated bonds can share electrons if adjacent p orbitals align."
    if mol.HasSubstructMatch(Chem.MolFromSmarts("C=O")):
        return start + "Move the carbonyl pi pair onto O to draw a minor contributor with C+ and O-."
    return start + "No supported delocalization pattern was found."


def _conformation(mol):
    from ._chair_reasoning import _chair_reasoning
    chair = _chair_reasoning(mol)
    if chair:
        return chair
    rings = mol.GetRingInfo().AtomRings()
    saturated = all(a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
                    and not a.GetFormalCharge() for a in mol.GetAtoms())
    if saturated and len(rings) == 1 and len(rings[0]) == 6:
        branches = sum(mol.GetAtomWithIdx(i).GetDegree() - 2 for i in rings[0])
        advice = ("The two chairs are equivalent." if not branches else
                  "The alkyl group usually prefers equatorial to avoid 1,3-diaxial crowding."
                  if branches == 1 else
                  "Draw both chairs and compare axial crowding; no specific chair is ranked here.")
        return ("A cyclohexane chair keeps adjacent bonds staggered. A ring flip swaps axial "
                "and equatorial but preserves up and down. " + advice)
    if saturated and not rings and mol.GetNumAtoms() >= 2:
        if mol.GetNumAtoms() == 4 and max(a.GetDegree() for a in mol.GetAtoms()) == 2:
            return ("Look down the central C-C bond of butane. The staggered anti conformer "
                    "(180 degrees between methyl groups) is lower in energy than gauche "
                    "(60 degrees) because the methyl groups are farther apart. Eclipsing "
                    "bonds adds torsional strain.")
        return ("Look along a C-C bond in a Newman projection. Staggered bonds usually reduce "
                "torsional strain compared with eclipsed bonds. Compare close contacts too.")
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;+0]-C=O")):
        return "Amide C-N rotation is restricted: nitrogen lone-pair donation gives partial double-bond character."
    return "No conformer ranked. Supply an open-chain alkane or an alkyl-substituted cyclohexane for a steric comparison."


def _naming(mol):
    result = structure_name(mol, online=False)
    if not result["name"]:
        return "No exact match in the offline naming library. Identify the principal group and its parent before numbering."
    common = f" (also called {result['title']})" if result["title"] else ""
    return (f"Offline name: {result['name']}{common}. Formula: {result['formula']}. "
            "The match uses connectivity and supplied stereochemistry. A formula alone "
            "cannot distinguish structural isomers.")


def _acid_site(mol):
    """Gate whole structures before trusting local teaching ranges."""
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        return None
    key = Chem.MolToSmiles(mol)
    if key not in ("Oc1ccccc1", "O=C(O)c1ccccc1", "O=C(O)CF", "O=C(O)CCl", "O=C(O)CBr",
                   "O=C(O)C(F)(F)F", "O=C(O)C(Cl)(Cl)Cl"):
        if mol.GetRingInfo().NumRings() or any(a.GetFormalCharge() for a in mol.GetAtoms()):
            return None
        # After removing saturated carbons, allow just one simple donor motif.
        other = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 6
                 or a.GetHybridization() != Chem.HybridizationType.SP3}
        allowed = ("[OH,SH]", "[OH]-C=O", "[CH]#C", "[CX3;H0]=O")
        if other and not any(set(hit) == other for pattern in allowed
                             for hit in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))):
            return None
    rows = compare_acidity([mol])
    if rows.empty:
        return None
    # A symmetric ketone can have one alpha site tagged only as generic
    # "alpha carbonyl" because substructure matching collapses equivalent hits.
    # Carboxylic acids also have much weaker alpha C-H sites.
    specific = rows[rows.class_name != "alpha carbonyl"]
    return None if specific.empty else specific.iloc[0]


def _acidity(mols, structures):
    # A qualitative aqueous comparison, not a general substitution rule.
    series = ("CO", "CCO", "CC(C)O", "CC(C)(C)O")
    if len(mols) == len(series):
        labels = {Chem.MolToSmiles(m): s for m, s in zip(mols, structures)}
        if labels.keys() == set(series):
            return ("In water, increasing acidity: " + " < ".join(labels[s] for s in reversed(series))
                    + ". Removing the O-H proton gives an alkoxide. More methyl groups around "
                    "the oxygen-bearing carbon hinder hydration of the negative oxygen, making "
                    "the conjugate base less stabilized. The methanol–ethanol difference is small; "
                    "do not assume this order in other solvents.")
    sites = [_acid_site(m) for m in mols]
    if any(site is None for site in sites):
        return ("No acidity ranking: at least one structure is outside the simple donor model. "
                "Identify the proton lost and compare the conjugate bases in the same solvent.")
    lines = ["Lower pKa means a stronger acid. These are rough class ranges, not measurements; solvent matters."]
    for smiles, site in zip(structures, sites):
        lines.append(f"{smiles}: {site.class_name}, example donor atom {site.atom}, pKa {site.low:g}–{site.high:g}.")
    if len(sites) > 1:
        order = sorted(range(len(sites)), key=lambda i: sites[i].low)
        if any(sites[i].high >= sites[j].low for i, j in zip(order, order[1:])):
            lines.append("No acidity ranking: the estimated ranges overlap.")
        else:
            lines.append("Strongest to weakest acid: " + " > ".join(structures[i] for i in order) + ".")
    lines.append("Remove H+ and leave the bond pair behind. Stabilizing the resulting conjugate "
                 "base favors acidity; for example, a carboxylate shares charge over two oxygens.")
    if any(site.class_name == "phenol" for site in sites):
        lines.append("Phenoxide can spread charge into the ring; a simple alkoxide cannot.")
    if any(a.GetAtomicNum() in (9, 17, 35) for mol in mols for a in mol.GetAtoms()):
        lines.append("Nearby halogens withdraw electron density through sigma bonds, stabilizing the carboxylate.")
    return "\n".join(lines)


def _aromaticity(mol):
    details = aromaticity(mol, return_details=True)
    return f"{details['classification']}. {details['reason']}"


def _basicity(mols, structures):
    """Rank only isolated neutral nitrogen bases with disjoint teaching ranges."""
    lines = ["Compare the pKa of BH+ in water. A higher conjugate-acid pKa indicates a stronger base."]
    sites = []
    for text, mol in zip(structures, mols):
        rows = basic_sites(mol)
        simple = (sum(a.GetAtomicNum() == 7 for a in mol.GetAtoms()) == 1
                  and all(not (a.GetFormalCharge() or a.GetIsotope()) for a in mol.GetAtoms()))
        site = rows.iloc[0] if simple and len(rows) == 1 else None
        if site is not None:
            label = site.class_name
            if label == "amine":
                rings = mol.GetRingInfo().AtomRings()
                simple = (mol.GetNumAtoms() > 1 and (not rings or
                          (len(rings) == 1 and len(rings[0]) in (5, 6)))
                          and all(a.GetAtomicNum() in (6, 7) for a in mol.GetAtoms())
                          and all(b.GetBondType() == Chem.BondType.SINGLE for b in mol.GetBonds()))
            elif label == "aniline":
                simple = Chem.MolToSmiles(mol) == "Nc1ccccc1"
            else:
                simple = (label.endswith("pyridine") and mol.GetRingInfo().NumRings() == 1
                          and sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) <= 1
                          and all(a.GetIsAromatic() or a.GetAtomicNum() in (8, 17)
                                  or (a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3)
                                  for a in mol.GetAtoms()))
        if site is None or not simple:
            lines.append(f"{text}: outside the single nitrogen model. No basicity ranking.")
            return "\n".join(lines)
        sites.append(site)
        lines.append(f"{text}: {label}, nitrogen {site.atom}, estimated pKa of BH+ {site.low:g}–{site.high:g}.")
    if len(sites) > 1:
        order = sorted(range(len(sites)), key=lambda i: -sites[i].low)
        if any(sites[i].low <= sites[j].high for i, j in zip(order, order[1:])):
            lines.append("No basicity ranking: the ranges overlap.")
        else:
            lines.append("Strongest to weakest base: " + " > ".join(structures[i] for i in order) + ".")
    if any(s.class_name == "aniline" for s in sites):
        lines.append("Aniline shares its nitrogen lone pair with the ring. Protonation removes that stabilization.")
    if any(s.class_name.endswith("pyridine") for s in sites):
        lines.append("The pyridine lone pair lies outside the aromatic pi system and can accept a proton.")
    return "\n".join(lines)


def _carbocations(mols, structures):
    lines = ["Compare the drawn ions before any shift. Count alkyl groups directly attached to C+."]
    degrees = []
    for text, mol in zip(structures, mols):
        charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
        if (len(charged) != 1 or charged[0].GetFormalCharge() != 1
                or any(a.GetAtomicNum() != 6 or a.GetIsotope() for a in mol.GetAtoms())
                or mol.GetRingInfo().NumRings()
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())):
            return ("No stability ranking. Use acyclic saturated alkyl carbocations with a single C+. "
                    "Check resonance, neighboring heteroatoms and ring strain separately.")
        degree = charged[0].GetDegree()
        degrees.append(degree)
        label = ("methyl", "primary", "secondary", "tertiary")[degree]
        lines.append(f"{text}: carbon {charged[0].GetIdx()} is {label}.")
    if len(degrees) > 1:
        if len(set(degrees)) != len(degrees):
            lines.append("No complete stability ranking: substitution alone cannot break a tie.")
        else:
            order = sorted(range(len(degrees)), key=degrees.__getitem__, reverse=True)
            lines.append("More to less stabilized in the simple alkyl model: " +
                         " > ".join(structures[i] for i in order) + ".")
    lines.append("Adjacent sigma bonds can donate into the empty p orbital (hyperconjugation). "
                 "This comparison does not predict a product ratio or prove the ions are isolable.")
    return "\n".join(lines)


def _configuration(mol):
    Chem.AssignCIPLabels(mol)
    labels = []
    for site in Chem.FindPotentialStereo(mol):
        if site.type == Chem.StereoType.Atom_Tetrahedral:
            obj = mol.GetAtomWithIdx(site.centeredOn)
            name = f"{obj.GetSymbol()}[{site.centeredOn}]"
        elif site.type == Chem.StereoType.Bond_Double:
            obj = mol.GetBondWithIdx(site.centeredOn)
            name = f"bond {obj.GetBeginAtomIdx()}={obj.GetEndAtomIdx()}"
        else:
            return "Cannot assign this type of stereochemistry."
        labels.append(name + ": " + (obj.GetProp("_CIPCode") if obj.HasProp("_CIPCode") else "Unassigned"))
    return "; ".join(labels) or "No tetrahedral or double-bond stereogenic site detected."


def _relationship(mols, structures):
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    if len(mols) != 2:
        raise ValueError("Enter exactly two structures separated by a semicolon.")
    a, b = mols
    if any(atom.GetIsotope() or atom.GetFormalCharge() for m in mols for atom in m.GetAtoms()):
        return "Cannot assign a relationship here for isotope labels or charged sites."
    formulas = [CalcMolFormula(m) for m in mols]
    if formulas[0] != formulas[1]:
        return f"Not isomers: the formulas differ ({formulas[0]} and {formulas[1]})."
    if Chem.MolToSmiles(a, False) != Chem.MolToSmiles(b, False):
        return f"Constitutional isomers: both have formula {formulas[0]} but their bond graphs differ."
    details = "\n".join(f"Structure {i}: {_configuration(m)}" for i, m in enumerate(mols, 1))
    if "Unassigned" in details or "Cannot assign" in details:
        return details + "\nCannot assign an exact relationship without complete stereochemistry."
    if Chem.MolToSmiles(a) == Chem.MolToSmiles(b):
        return details + "\nIdentical compounds: the same stereochemical graph survives atom renumbering."
    mirror = Chem.Mol(a)
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    reason = ("\nReflect structure 1 by reversing tetrahedral centers while retaining alkene geometry. "
              "Compare after allowing for symmetry. ")
    if Chem.MolToSmiles(mirror) == Chem.MolToSmiles(b):
        return details + reason + "Enantiomers: only the mirror image matches structure 2."
    return details + reason + "Diastereomers: neither the original nor its mirror matches structure 2."


def _concept(task, structures):
    """Explain a concept using zero-based RDKit atom indices in input order."""
    explain = {"configuration": _configuration, "carbon classes": _carbon_classes, "hybridization": _hybridization, "resonance": _resonance,
               "conformation": _conformation, "naming": _naming, "aromaticity": _aromaticity}
    compare = {"relationship": _relationship, "acidity": _acidity, "basicity": _basicity, "carbocation stability": _carbocations}
    if task not in explain and task not in compare:
        raise ValueError("Choose a concept: " + ", ".join([*explain, *compare]))
    if not structures:
        return "Supply at least one SMILES structure."
    mols = []
    for text in structures:
        try:
            with Chem.rdBase.BlockLogs():
                mol = _structure_mol(text)
        except ValueError:
            return "Supply valid SMILES, one molecule per entry."
        if len(Chem.GetMolFrags(mol)) != 1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            return "Supply one connected, closed-shell molecule per entry."
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        mols.append(mol)
    prefix = "Atom indices start at 0 in each parsed SMILES.\n" if task in (
        "configuration", "carbon classes", "hybridization", "resonance", *compare) else ""
    if task == "configuration":
        prefix += ("Rank ligands by CIP priority. With priority 4 away, 1→2→3 clockwise is R, "
                   "counterclockwise is S. Higher-priority groups on opposite alkene sides give E; "
                   "on the same side they give Z.\n")
    if task in compare:
        return prefix + compare[task](mols, structures)
    if task == "aromaticity":
        prefix = ("Check for a planar ring of overlapping p orbitals before counting pi electrons. "
                  "For a simple conjugated circuit, 4n+2 favors aromaticity; 4n is antiaromatic "
                  "only if the circuit stays planar and conjugated.\n")
    return prefix + "\n".join(f"{s}: {explain[task](m)}" for s, m in zip(structures, mols))
