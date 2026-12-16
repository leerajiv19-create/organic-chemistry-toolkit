from rdkit.Chem import AllChem
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
from numbers import Integral
from IPython.display import display
from importlib import import_module
import numpy as np
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

# Optional tools are imported only in the functions that use them.


_MOLECULE_CACHE = {}
_PUBCHEM_CACHE = {}


def clear_cache():
    """Clear cached PubChem and molecule lookups."""
    _MOLECULE_CACHE.clear()
    _PUBCHEM_CACHE.clear()


def _require_module(module_name, install_hint=None):
    """Import an optional dependency or raise a clear installation error."""
    try:
        return import_module(module_name)
    except ImportError as exc:
        hint = f" Install with: {install_hint}" if install_hint else ""
        raise ImportError(f"Optional dependency {module_name!r} is required.{hint}") from exc


def _mol_label(name):
    """Return a readable string label for a name, SMILES, CID, or RDKit Mol."""
    if isinstance(name, Chem.Mol):
        if name.HasProp("_Name") and name.GetProp("_Name").strip():
            return name.GetProp("_Name").strip()
        return Chem.MolToSmiles(name, isomericSmiles=True)
    return str(name)


def _pubchem_smiles(compound):
    """Extract the best available SMILES string from a pubchempy Compound."""
    return (
        getattr(compound, "isomeric_smiles", None)
        or getattr(compound, "canonical_smiles", None)
        or getattr(compound, "smiles", None)
        or getattr(compound, "connectivity_smiles", None)
    )


def _embed_3d(name, *, optimize=True, random_seed=42, add_hs=True):
    """Build a 3D RDKit conformer with ETKDGv3 and MMFF94 (or UFF fallback)."""
    mol = molecule(name)
    if add_hs:
        mol = Chem.AddHs(mol)

    etkdg = getattr(AllChem, "ETKDGv3", AllChem.ETKDG)
    params = etkdg()
    params.randomSeed = random_seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise ValueError(f"RDKit could not embed {_mol_label(name)!r} in 3D.")

    if optimize:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    return mol


def _safe_gasteiger(mol):
    """Compute Gasteiger partial charges and verify all values are finite."""
    AllChem.ComputeGasteigerCharges(mol)
    charges = []
    for atom in mol.GetAtoms():
        raw = atom.GetProp("_GasteigerCharge") if atom.HasProp("_GasteigerCharge") else "nan"
        q = float(raw)
        if not np.isfinite(q):
            raise ValueError(
                f"Gasteiger partial charge is undefined for atom {atom.GetIdx()} ({atom.GetSymbol()})."
            )
        charges.append(q)
    return np.array(charges, dtype=float)


def _validate_dihedral_atoms(mol, a, b, c, d):
    """Validate four distinct, sequentially bonded atom indices a-b-c-d."""
    indices = (a, b, c, d)
    n = mol.GetNumAtoms()
    for idx in indices:
        if isinstance(idx, bool) or not isinstance(idx, Integral) or not (0 <= int(idx) < n):
            raise ValueError(f"Atom index {idx!r} is out of range (0..{n - 1}).")
    ints = tuple(int(idx) for idx in indices)
    if len(set(ints)) != 4:
        raise ValueError("Dihedral atom indices (a, b, c, d) must be four distinct atoms.")
    for u, v in ((ints[0], ints[1]), (ints[1], ints[2]), (ints[2], ints[3])):
        if mol.GetBondBetweenAtoms(u, v) is None:
            raise ValueError(f"Atoms {u} and {v} are not bonded; pass bonded atoms a-b-c-d.")
    return ints


_group_patterns = {
    "Alcohol": "[OX2H][CX4]",
    "Phenol": "[OX2H]c",
    "Alkene": "[CX3]=[CX3]",
    "Alkyne": "[CX2]#[CX2]",
    "Aldehyde": "[$([CX3H1](=O)[#6]),$([CX3H2]=O)]",
    "Ketone": "[#6][CX3](=O)[#6]",
    "Carboxylic acid": "[CX3](=O)[OX2H]",
    "Anhydride": "[CX3](=O)[OX2][CX3](=O)",
    "Acid halide": "[CX3](=O)[F,Cl,Br,I]",
    "Ester": "[CX3;!$(C(=O)O[CX3]=O)](=O)[OX2][#6]",
    "Amide": "[CX3](=O)[NX3]",
    "Nitrile": "[CX2]#[NX1]",
    "Nitro": "[NX3+](=O)[O-]",
    "Ether": "[#6][OX2;!$(OC=O)][#6]",
    "Epoxide": "[OX2r3]1[#6r3][#6r3]1",
    "Thiol": "[SX2H][CX4]",
    "Amine": "[NX3;+0;!$(NC=O);!$(N=*);!$([N+](=O)[O-])]",
    "Alkyl halide": "[CX4][F,Cl,Br,I]",
}


def molecule(name):
    """Return a copy of an RDKit molecule, or resolve SMILES, a name, or a PubChem CID.

    SMILES and RDKit molecules work offline. Name and CID lookup need PubChem.
    Resolved PubChem lookups are cached in memory for the current session.
    """
    if isinstance(name, Chem.Mol):
        return Chem.Mol(name)
    if isinstance(name, bool) or not isinstance(name, (str, Integral)):
        raise TypeError("Pass a nonempty name or SMILES, a positive CID, or an RDKit molecule.")

    if isinstance(name, str):
        key = name.strip()
        if not key:
            raise ValueError("Name or SMILES cannot be empty.")
        with Chem.rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(key)
        if mol is not None:
            return mol
        cache_key = ("name", key.lower())
    else:
        cid = int(name)
        if cid <= 0:
            raise ValueError("PubChem CID must be positive.")
        key = cid
        cache_key = ("cid", cid)

    if cache_key in _MOLECULE_CACHE:
        return Chem.Mol(_MOLECULE_CACHE[cache_key])

    pcp = _require_module("pubchempy", "%pip install pubchempy requests")

    try:
        if isinstance(key, int):
            compound = pcp.Compound.from_cid(key)
        else:
            matches = pcp.get_compounds(key, "name")
            if not matches:
                raise ValueError(f"Compound {key!r} not found. Try a SMILES string instead.")
            compound = matches[0]
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"PubChem lookup failed for {key!r}: {exc}") from exc

    smiles = _pubchem_smiles(compound)
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        raise ValueError(f"Could not construct a molecule for {key!r} from PubChem.")
    _MOLECULE_CACHE[cache_key] = Chem.Mol(mol)
    return mol


def view3D(name):
    """Render an interactive 3D ball-and-stick structure using py3Dmol."""
    py3Dmol = _require_module("py3Dmol", "%pip install py3Dmol")
    mol = _embed_3d(name, optimize=True, add_hs=True)

    viewer = py3Dmol.view(width=600, height=400)
    viewer.addModel(Chem.MolToMolBlock(mol), "mol")
    viewer.setStyle({"stick": {}, "sphere": {"scale": 0.3}})
    viewer.zoomTo()
    viewer.show()


def resonance(name, max_display=12):
    """Enumerate and draw resonance structures for a molecule."""
    mol = molecule(name)
    structures = list(Chem.ResonanceMolSupplier(mol))
    print("Resonance structures:", len(structures))
    if not structures:
        return Draw.MolToImage(mol, size=(400, 300))

    shown = structures[:max_display]
    if len(structures) > max_display:
        print(f"Showing first {max_display} of {len(structures)} resonance structures.")
    return Draw.MolsToGridImage(
        shown,
        molsPerRow=3,
        subImgSize=(250, 250),
        legends=[f"Structure {i + 1}" for i in range(len(shown))],
    )


def tautomers(name, max_display=12):
    """Enumerate and draw tautomers using RDKit's TautomerEnumerator."""
    mol = molecule(name)
    enumerator = rdMolStandardize.TautomerEnumerator()
    structures = list(enumerator.Enumerate(mol))
    print("Number of tautomers:", len(structures))

    shown = structures[:max_display]
    if len(structures) > max_display:
        print(f"Showing first {max_display} of {len(structures)} tautomers.")
    return Draw.MolsToGridImage(
        shown,
        molsPerRow=3,
        subImgSize=(250, 250),
        legends=[f"Tautomer {i + 1}" for i in range(len(shown))],
    )


def stereoisomers(name, include_assigned=True, max_display=12):
    """Enumerate stereoisomers (tetrahedral and E/Z double-bond centers)."""
    mol = molecule(name)

    try:
        from rdkit.Chem.EnumerateStereoisomers import (
            EnumerateStereoisomers,
            StereoEnumerationOptions,
        )

        options = StereoEnumerationOptions(
            onlyUnassigned=not include_assigned,
            unique=True,
        )
        structures = list(EnumerateStereoisomers(mol, options=options))
    except ImportError:
        if include_assigned:
            Chem.RemoveStereochemistry(mol)
        from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

        structures = list(EnumerateStereoisomers(mol))

    print("Number of stereoisomers:", len(structures))
    shown = structures[:max_display]
    if len(structures) > max_display:
        print(f"Showing first {max_display} of {len(structures)} stereoisomers.")
    return Draw.MolsToGridImage(
        shown,
        molsPerRow=3,
        subImgSize=(250, 250),
        legends=[f"Isomer {i + 1}" for i in range(len(shown))],
    )


def chirality(name):
    """Identify R/S/unassigned tetrahedral stereocentres and annotate the 2D drawing."""
    mol = molecule(name)
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True)

    for index, configuration in centres:
        mol.GetAtomWithIdx(index).SetProp("atomNote", configuration)

    print("Number of stereocentres:", len(centres))
    print("Configurations:", centres)
    return Draw.MolToImage(mol, size=(500, 400))


def functional_groups(name):
    """Detect common organic functional groups and highlight matching atoms."""
    mol = molecule(name)

    groups = _group_patterns
    atoms = set()
    found = False

    for group, smarts in groups.items():
        pattern = Chem.MolFromSmarts(smarts)
        matches = mol.GetSubstructMatches(pattern)
        if matches:
            found = True
            print(f"{group}: {len(matches)}")
            for match in matches:
                atoms.update(match)

    n_aromatic = rdMolDescriptors.CalcNumAromaticRings(mol)
    if n_aromatic:
        found = True
        print(f"Aromatic ring: {n_aromatic}")
        for atom in mol.GetAtoms():
            if atom.GetIsAromatic():
                atoms.add(atom.GetIdx())

    if not found:
        print("No listed functional groups matched.")

    return Draw.MolToImage(mol, highlightAtoms=list(atoms), size=(500, 400))


def properties(name):
    """Print core physicochemical descriptors and return a 2D structure image."""
    mol = molecule(name)

    print("Compound:", _mol_label(name))
    print("Formula:", rdMolDescriptors.CalcMolFormula(mol))
    print("Molar mass:", round(Descriptors.MolWt(mol), 3), "g/mol")
    print("Exact mass:", round(Descriptors.ExactMolWt(mol), 5), "Da")
    print("LogP:", round(Descriptors.MolLogP(mol), 3))
    print("H-bond donors:", Descriptors.NumHDonors(mol))
    print("H-bond acceptors:", Descriptors.NumHAcceptors(mol))
    print("Rotatable bonds:", Descriptors.NumRotatableBonds(mol))
    print("Total rings:", rdMolDescriptors.CalcNumRings(mol))
    print("Aromatic rings:", rdMolDescriptors.CalcNumAromaticRings(mol))
    print("Formal charge:", Chem.GetFormalCharge(mol))
    print("Polar surface area:", round(Descriptors.TPSA(mol), 2), "Å²")

    return Draw.MolToImage(mol, size=(500, 400))


def hybridization(name):
    """Label each heavy atom with its RDKit hybridization state."""
    mol = molecule(name)
    for atom in mol.GetAtoms():
        atom.SetProp("atomNote", str(atom.GetHybridization()))
    return Draw.MolToImage(mol, size=(500, 400))


def aromaticity(name, *, return_details=False):
    """Highlight RDKit aromatic atoms. Request details for simple monocyclic carbon ring teaching cases."""
    mol = molecule(name)
    atoms = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIsAromatic()]
    image = Draw.MolToImage(mol, highlightAtoms=atoms, size=(500, 400))
    if not return_details:
        return image
    rings = mol.GetRingInfo().AtomRings()
    label, reason = "unresolved", "Check conjugation and geometry; highlighting is a graph convention."
    if not rings:
        label, reason = "nonaromatic", "No ring."
    elif len(rings) == 1:
        ring = [mol.GetAtomWithIdx(i) for i in rings[0]]
        if any(a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
               and not a.GetFormalCharge() for a in ring):
            label, reason = "nonaromatic", "A saturated carbon interrupts cyclic conjugation."
        elif (len(ring) == mol.GetNumAtoms() and all(a.GetAtomicNum() == 6 and not a.GetNumRadicalElectrons()
              and a.GetHybridization() in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP3)
              for a in ring) and sum(abs(a.GetFormalCharge()) for a in ring) <= 1):
            electrons = len(ring) - Chem.GetFormalCharge(mol)
            if len(ring) in (8, 10) and not Chem.GetFormalCharge(mol):
                label, reason = "nonaromatic", "Ordinary parent annulene assumed nonplanar; no geometry computed."
            elif len(ring) <= 7 and electrons % 4 == 0:
                label, reason = "antiaromatic", f"{electrons} π electrons assuming planar continuous conjugation."
            elif len(ring) <= 7 and electrons % 4 == 2:
                label, reason = "aromatic", f"{electrons} π electrons assuming planar continuous conjugation."
        elif len(ring) in (5, 6) and all(a.GetIsAromatic() for a in ring):
            label, reason = "aromatic", "Small aromatic ring according to RDKit."
    return {"classification": label, "reason": reason, "image": image, "aromatic_atoms": atoms}


def partial_charges(name):
    """Compute and display Gasteiger partial charges on each atom."""
    mol = molecule(name)
    charges = _safe_gasteiger(mol)
    for atom, charge in zip(mol.GetAtoms(), charges):
        atom.SetProp("atomNote", f"{charge:+.3f}")
    return Draw.MolToImage(mol, size=(500, 400))


def carbon_nmr(name):
    """Estimate symmetry-distinct ¹³C NMR environments using canonical ranking."""
    mol = molecule(name)
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
    environments = {}
    counts = {}

    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "C":
            rank = ranks[atom.GetIdx()]
            if rank not in environments:
                label = len(environments) + 1
                environments[rank] = label
                counts[label] = 0
            label = environments[rank]
            counts[label] += 1
            atom.SetProp("atomNote", str(label))

    print("Estimated carbon environments:", len(environments))
    for label, count in counts.items():
        print(f"  Signal {label}: {count} C")

    return Draw.MolToImage(mol, size=(500, 400))


def organic(name):
    """Run an all-in-one structural, electronic, and 3D overview of a compound."""
    print("MOLECULAR PROPERTIES")
    display(properties(name))

    print("\nFUNCTIONAL GROUPS")
    display(functional_groups(name))

    print("\nSTEREOCHEMISTRY")
    display(chirality(name))

    print("\nHYBRIDIZATION")
    display(hybridization(name))

    print("\nPARTIAL CHARGES")
    display(partial_charges(name))

    print("\nCARBON NMR ENVIRONMENTS")
    display(carbon_nmr(name))

    print("\nRESONANCE STRUCTURES")
    display(resonance(name))

    print("\nTAUTOMERS")
    display(tautomers(name))

    print("\n3D STRUCTURE")
    try:
        view3D(name)
    except ImportError as exc:
        print(exc)


def unsaturation(name):
    """Compute the degree of unsaturation (DBE) and display the structure."""
    base_mol = molecule(name)
    mol = Chem.AddHs(base_mol)
    elements = [atom.GetSymbol() for atom in mol.GetAtoms()]

    C = elements.count("C")
    H = elements.count("H")
    N = elements.count("N")
    P = elements.count("P")
    X = sum(elements.count(x) for x in ("F", "Cl", "Br", "I"))

    dbe = (2 * C + 2 + N + P - H - X) / 2
    dbe_display = int(dbe) if dbe.is_integer() else dbe

    print("Formula:", rdMolDescriptors.CalcMolFormula(mol))
    print("Degree of unsaturation:", dbe_display)
    if Chem.GetFormalCharge(base_mol) != 0:
        print("Note: simple neutral-valence DBE formula applied to a charged species.")

    return Draw.MolToImage(base_mol, size=(500, 400))


def _has_unassigned_stereo(mol):
    """Return True if the molecule has unassigned chiral centers or double bonds."""
    if any(cfg == "?" for _, cfg in Chem.FindMolChiralCenters(mol, includeUnassigned=True)):
        return True
    find_potential = getattr(Chem, "FindPotentialStereo", None)
    if find_potential is not None:
        for info in find_potential(mol):
            if info.specified == Chem.StereoSpecified.Unspecified:
                return True
    return False


def compare_isomers(name1, name2):
    """Determine the isomeric relationship between two structures."""
    mol1 = molecule(name1)
    mol2 = molecule(name2)

    formula1 = rdMolDescriptors.CalcMolFormula(mol1)
    formula2 = rdMolDescriptors.CalcMolFormula(mol2)

    s1 = Chem.MolToSmiles(mol1, isomericSmiles=True)
    s2 = Chem.MolToSmiles(mol2, isomericSmiles=True)

    c1 = Chem.MolToSmiles(mol1, isomericSmiles=False)
    c2 = Chem.MolToSmiles(mol2, isomericSmiles=False)

    mirror = Chem.Mol(mol1)
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    Chem.AssignStereochemistry(mirror, cleanIt=True, force=True)

    if formula1 != formula2:
        result = "Not isomers"
    elif s1 == s2:
        result = "Identical compounds"
    elif c1 != c2:
        result = "Constitutional isomers"
    elif _has_unassigned_stereo(mol1) or _has_unassigned_stereo(mol2):
        result = "Stereoisomers or same compound (unassigned stereochemistry present)"
    elif Chem.MolToSmiles(mirror, isomericSmiles=True) == s2:
        result = "Enantiomers"
    else:
        result = "Diastereomers"

    print(result)
    return Draw.MolsToGridImage(
        [mol1, mol2],
        legends=[_mol_label(name1), _mol_label(name2)],
        subImgSize=(300, 300),
    )


def mirror_image(name):
    """Generate and compare the tetrahedral mirror image of a molecule."""
    mol = molecule(name)
    if _has_unassigned_stereo(mol):
        print("Warning: unassigned stereochemistry detected; specify wedges/@ for chiral tests.")

    mirror = Chem.Mol(mol)
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    Chem.AssignStereochemistry(mirror, cleanIt=True, force=True)

    if Chem.MolToSmiles(mol, isomericSmiles=True) == Chem.MolToSmiles(mirror, isomericSmiles=True):
        print("Superimposable mirror image (achiral or meso)")
    else:
        print("Non-superimposable mirror image (chiral)")

    return Draw.MolsToGridImage(
        [mol, mirror],
        legends=["Original", "Mirror image"],
        subImgSize=(300, 300),
    )


def carbon_types(name):
    """Label carbons as 0°–4° based on the number of attached carbon neighbors."""
    mol = molecule(name)
    types = {0: "0°", 1: "1°", 2: "2°", 3: "3°", 4: "4°"}

    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "C":
            n = sum(neighbour.GetSymbol() == "C" for neighbour in atom.GetNeighbors())
            atom.SetProp("atomNote", types.get(n, f"{n}°"))

    return Draw.MolToImage(mol, size=(500, 400))


def hydrogen_nmr(name):
    """Estimate symmetry-distinct ¹H NMR environments and proton counts."""
    mol = Chem.AddHs(molecule(name))
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
    environments = {}
    counts = {}

    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "H":
            rank = ranks[atom.GetIdx()]
            if rank not in environments:
                label = len(environments) + 1
                environments[rank] = label
                counts[label] = 0
            label = environments[rank]
            counts[label] += 1
            atom.SetProp("atomNote", str(label))

    print("Estimated hydrogen environments:", len(environments))
    for label, count in counts.items():
        print(f"  Signal {label}: {count} H")
    if Chem.FindMolChiralCenters(mol, includeUnassigned=True):
        print("Note: molecule has stereocentre(s); diastereotopic CH2 protons are not separated here.")

    return Draw.MolToImage(mol, size=(600, 450))
