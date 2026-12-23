"""Small, offline locant grammar for drawing compounds from exam names."""

import re
from itertools import product

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


_ROOTS = ("meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec")
_GROUPS = {
    "methyl": "C", "ethyl": "CC", "propyl": "CCC", "isopropyl": "C(C)C",
    "methoxy": "OC", "ethoxy": "OCC", "fluoro": "F", "chloro": "Cl",
    "bromo": "Br", "iodo": "I", "mercapto": "S", "(methylthio)": "SC",
    "phenyl": "c1ccccc1",
}
_BRANCH = re.compile(r"(\d+(?:,\d+)*)-(di|tri|tetra)?(" +
                     "|".join(map(re.escape, _GROUPS)) + r")")
_ERROR = "Unsupported or ambiguous name. Check the parent, locants and stereo descriptors."


def _parent(text):
    """Read modern and older course forms, e.g. pent-1-ene and 1-pentene."""
    if text == "oxirane":
        return "OCC", True, [], []
    match = re.fullmatch(r"(?:(\d+(?:,\d+)?)-)?(cyclo)?(" + "|".join(_ROOTS) +
                         r")(an|ane|a)?(?:-(\d+(?:,\d+)?)-)?(ene|diene|ol|diol)?", text)
    if not match:
        raise ValueError(_ERROR)
    before, cyclic, root, link, after, suffix = match.groups()
    size = _ROOTS.index(root)+1
    if (cyclic and size < 3) or (before and after):
        raise ValueError(_ERROR)
    if not suffix:
        if link != "ane" or before or after:
            raise ValueError(_ERROR)
        return "C"*size, bool(cyclic), [], []
    if link != {"ene": None, "diene": "a", "ol": "an", "diol": "ane"}[suffix]:
        raise ValueError(_ERROR)
    positions = before or after
    if not positions and (cyclic or size <= 2 or (suffix == "ene" and size == 3)):
        positions = "1"
    if not positions:
        raise ValueError(_ERROR)
    indices = [int(i)-1 for i in positions.split(",")]
    if len(indices) != (2 if suffix.startswith("di") else 1) or not all(0 <= i < size for i in indices):
        raise ValueError(_ERROR)
    if suffix.endswith("ene"):
        if max(indices) >= size-1 or (len(indices) == 2 and abs(indices[0]-indices[1]) < 2):
            raise ValueError(_ERROR)
        return "C"*size, bool(cyclic), indices, []
    return "C"*size, bool(cyclic), [], indices


def _stereo(mol, descriptors, size):
    """Test requested local configurations at parent positions before canonicalization."""
    centers, bonds = {}, {}
    for site in Chem.FindPotentialStereo(mol):
        if site.type == Chem.StereoType.Atom_Tetrahedral and site.centeredOn < size:
            centers[site.centeredOn+1] = site.centeredOn
        elif site.type == Chem.StereoType.Bond_Double:
            bond = mol.GetBondWithIdx(site.centeredOn)
            bonds[min(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())+1] = site.centeredOn
    requests = {}
    for token in descriptors:
        label = token[-1]
        sites = centers if label in "RS" else bonds
        if len(token) == 1 and len(sites) != 1:
            raise ValueError("A stereo descriptor needs one unambiguous site or an explicit locant.")
        loc = int(token[:-1]) if len(token) > 1 else next(iter(sites))
        if loc not in sites or loc in requests:
            raise ValueError("Stereo descriptor is repeated or does not match a stereogenic site.")
        requests[loc] = label
    for signs in product((False, True), repeat=len(requests)):
        variant = Chem.Mol(mol)
        for (loc, label), flip in zip(requests.items(), signs):
            if label in "RS":
                atom = variant.GetAtomWithIdx(centers[loc])
                atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
                if flip:
                    atom.InvertChirality()
            else:
                bond = variant.GetBondWithIdx(bonds[loc])
                ends = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
                refs = [next(n.GetIdx() for n in variant.GetAtomWithIdx(i).GetNeighbors()
                             if n.GetIdx() not in ends) for i in ends]
                bond.SetStereoAtoms(*refs)
                bond.SetStereo(Chem.BondStereo.STEREOCIS if flip else Chem.BondStereo.STEREOTRANS)
        Chem.SetDoubleBondNeighborDirections(variant)
        Chem.AssignCIPLabels(variant)
        def matches(loc, label):
            site = (variant.GetAtomWithIdx(centers[loc]) if label in "RS"
                    else variant.GetBondWithIdx(bonds[loc]))
            return site.HasProp("_CIPCode") and site.GetProp("_CIPCode") == label
        if all(matches(loc, label) for loc, label in requests.items()):
            return variant, requests
    raise ValueError("Could not verify the requested configuration.")


def _branches(text):
    """Consume complete locant groups; return any unconsumed parent name."""
    branches = []
    while match := _BRANCH.match(text):
        places, count, group = match.groups()
        positions = places.split(",")
        if len(positions) != (None, "di", "tri", "tetra").index(count)+1:
            raise ValueError(_ERROR)
        branches.extend((int(i)-1, group) for i in positions)
        text = text[match.end():].removeprefix("-")
    return branches, text


def _phenyl(prefix):
    """Phenyl attached at C1; require explicit, unique substituent positions."""
    if len(prefix) > 100 or prefix.endswith("-"):
        return
    try:
        branches, rest = _branches(prefix)
    except ValueError:
        return
    if rest or len(dict(branches)) != len(branches) or any(
            not 1 <= i <= 5 or group not in {"fluoro", "chloro", "bromo", "iodo",
                                           "methoxy", "ethoxy", "methyl", "ethyl"} for i, group in branches):
        return
    ring = ["c1", "c", "c", "c", "c", "c1"]
    for i, group in branches:
        ring[i] += "(" + _GROUPS[group] + ")"
    return "".join(ring)


def _from_name(name):
    if not name or len(name) > 150:
        raise ValueError(_ERROR)
    text = re.sub(r",\s+", ",", name.strip().replace("–", "-").replace("−", "-"))
    ester = re.fullmatch(r"(methyl|ethyl|propyl|isopropyl) (formate|acetate|propionate|butyrate|"
                         r"methanoate|ethanoate|propanoate|butanoate)", text.lower())
    if ester:
        groups = ("formate", "acetate", "propionate", "butyrate",
                  "methanoate", "ethanoate", "propanoate", "butanoate")
        length = groups.index(ester[2]) % 4 + 1
        smiles = "C" * length + "(=O)O" + _GROUPS[ester[1]]
        mol = Chem.MolFromSmiles(smiles)
        return smiles, (f"{name}: {smiles} ({CalcMolFormula(mol)}). Count the carbonyl carbon "
                        f"within the {length}-carbon acid portion. Attach {ester[1]} to the "
                        "single-bonded ester oxygen.")
    prefix = re.match(r"^\((\d*[RSEZ](?:,\d*[RSEZ]){0,3})\)-", text)
    descriptors = prefix[1].split(",") if prefix else []
    text = text[prefix.end() if prefix else 0:].lower()
    branches, text = _branches(text)
    carbonyl = None
    ketone = re.fullmatch(r"(?:([1-9]\d?)-)?(cyclo)?(" + "|".join(_ROOTS) + r")an(?:-([1-9]\d?)-)?one", text)
    if text.endswith("anal") and text[:-4] in _ROOTS:
        chain, cyclic, double, alcohol = _parent(text[:-4] + "ane")
        carbonyl = 0
    elif ketone:
        before, ring, root, after = ketone.groups()
        chain, cyclic, double, alcohol = _parent((ring or "") + root + "ane")
        if (before and after) or not (before or after or cyclic or len(chain) in (3, 4)):
            raise ValueError(_ERROR)
        carbonyl = int(before or after or (1 if cyclic else 2)) - 1
        if (cyclic and carbonyl != 0) or (not cyclic and not 0 < carbonyl < len(chain)-1):
            raise ValueError(_ERROR)
    else:
        chain, cyclic, double, alcohol = _parent(text)
    size = len(chain)
    graph = Chem.RWMol(Chem.MolFromSmiles(chain))
    if cyclic:
        graph.AddBond(size-1, 0, Chem.BondType.SINGLE)
    if carbonyl is not None:
        if any(i == carbonyl for i, _ in branches):
            raise ValueError(_ERROR)
        graph.AddBond(carbonyl, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    for i in double:
        graph.GetBondBetweenAtoms(i, i+1).SetBondType(Chem.BondType.DOUBLE)
    for i, group in branches + [(i, "OH") for i in alcohol]:
        if not 0 <= i < size or chain[i] != "C":
            raise ValueError(_ERROR)
        start = graph.GetNumAtoms()
        graph.InsertMol(Chem.MolFromSmiles("O" if group == "OH" else _GROUPS[group]))
        graph.AddBond(i, start, Chem.BondType.SINGLE)
    with Chem.rdBase.BlockLogs():
        if Chem.SanitizeMol(graph, catchErrors=True):
            raise ValueError("These positions would exceed an atom's valence.")
    mol, assigned = _stereo(graph, descriptors, size)
    smiles = Chem.MolToSmiles(mol)
    lines = [f"{name}: {smiles} ({CalcMolFormula(mol)}).",
             "Start with " + ("a three-membered ring with O at position 1" if chain == "OCC"
                              else f"a {size}-carbon " + ("ring" if cyclic else "chain")) +
             ". Positions below are name locants, not SMILES atom indices."]
    lines.extend(f"Place C=C between positions {i+1} and {i+2}." for i in double)
    if carbonyl is not None:
        lines.append(f"Place C=O at position {carbonyl+1}.")
    lines.extend(f"Attach {group} at position {i+1}." for i, group in branches + [(i, "OH") for i in alcohol])
    for loc, label in assigned.items():
        rule = ("orient the lowest priority away; priorities 1→2→3 run " +
                ("clockwise" if label == "R" else "counterclockwise") if label in "RS" else
                "the higher-priority groups are on " + ("opposite sides" if label == "E" else "the same side"))
        lines.append(f"Position {loc}: {label} verified by CIP; {rule}.")
    if any(s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(mol)):
        lines.append("Unspecified stereochemistry is left open; this name does not select a unique stereoisomer.")
    return smiles, "\n".join(lines)
