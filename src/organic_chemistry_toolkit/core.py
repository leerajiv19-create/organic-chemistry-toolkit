from rdkit.Chem import AllChem
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
from numbers import Integral
import re
from IPython.display import display
from importlib import import_module
import numpy as np
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

# Optional tools are imported only in the functions that use them.


_MOLECULE_CACHE = {}
_PUBCHEM_CACHE = {}


def clear_cache():
    """Clear cached PubChem, molecule, medium, feature and polar search lookups."""
    from ._reactivity import _feature_matches
    from ._medium import _medium
    from ._polar_prediction import _checked
    _feature_matches.cache_clear()
    _medium.cache_clear()
    _checked.cache_clear()
    _MOLECULE_CACHE.clear()
    _PUBCHEM_CACHE.clear()


def _require_module(module_name, install_hint=None):
    """Import an optional dependency or raise a clear installation error."""
    try:
        return import_module(module_name)
    except ImportError as exc:
        hint = f" Install with: {install_hint}" if install_hint else ""
        raise ImportError(f"Optional dependency {module_name!r} is required.{hint}") from exc


def _require_fmcs():
    """Load RDKit's native maximum-common-substructure search only on request."""
    try:
        return import_module("rdkit.Chem.rdFMCS")
    except ImportError as exc:
        raise ImportError(
            "Only common_structure and structure_difference require RDKit's rdFMCS "
            f"extension. It could not be loaded: {exc}"
        ) from exc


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
    "Geminal diol": "[CX4;!$(C(O)(O)[!#6;!#1])]([OH])[OH]",
    "Carbamate": "[NX3][CX3](=O)[OX2][#6]",
    "Imine": "[CX3;!$(C([N,O,S])=N)]=[NX2;+0;!$(N-[O,N])]",
    "Enamine": "[NX3;+0;!$(NC=O);!$(NS=O)]-[CX3]=[CX3]",
    "Sulfone": "[#6][SX4](=O)(=O)[#6]",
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
    "Acetal": "[CX4;!$(C([!#6;!#1])([!#6;!#1])[!#6;!#1])]([OX2H0;!$(OC=O)][#6])[OX2H0;!$(OC=O)][#6]",
    "Hemiacetal": "[CX4;!$(C([!#6;!#1])([!#6;!#1])[!#6;!#1])]([OX2H])[OX2H0;!$(OC=O)][#6]",
    "Epoxide": "[OX2r3]1[#6r3][#6r3]1",
    "Thiol": "[SX2H][CX4]",
    "Amine": "[NX3;+0;!$(NC=O);!$(N=*);!$([N+](=O)[O-])]",
    "Alkyl halide": "[CX4][F,Cl,Br,I]",
}


def _unclosed_ring(text):
    """Identify unmatched ring labels only for SMILES-like input after parsing fails."""
    # Preserve formula lookups (N2O, PCl3, etc.) when each element appears once.
    elements = re.findall(r"([A-Z][a-z]?)\d*", text)
    if len(elements) == len(set(elements)) and re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", text):
        return None
    # Ignore isotope, atom-map and hydrogen counts inside bracket atoms.
    tokens = re.findall(r"\[[^\[\]\s]+\]|Cl|Br|[BCNOPSFIbcnops*]|%\d{2}|\d|[-=#$:/\\().]", text)
    if "".join(tokens) != text:
        return None
    opened = {}
    for i, token in enumerate(tokens):
        if token.isdecimal() or token.startswith("%"):
            if token in opened:
                del opened[token]
            else:
                opened[token] = i
    # A trailing number alone is ambiguous with a compound name or formula.
    return next((label for label, i in opened.items()
                 if i and any(t[0].isalpha() or t[0] in "[*" for t in tokens[i+1:])), None)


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
        if label := _unclosed_ring(key):
            raise ValueError(
                f"Invalid SMILES: unclosed ring {label}. Use {label} again at the other "
                "end of the ring bond, or remove it for an open chain."
            )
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
    """Draw indexed resonance contributors with fixed nuclei (bounded enumeration)."""
    from ._resonance_reasoning import _drawing_forms
    if not isinstance(max_display, int) or isinstance(max_display, bool) or max_display < 1:
        raise ValueError("max_display must be a positive integer")
    mol = molecule(name)
    structures, capped = _drawing_forms(mol)
    print("Resonance structures:", len(structures))
    if capped:
        print("Search capped; more contributors may exist.")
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


def _enehydrazines(mol):
    """One alpha-H shift in a neutral arylhydrazone, without assigning alkene geometry."""
    pattern = Chem.MolFromSmarts("[CX4;+0;!H0]-[CX3;+0]=[NX2;+0]-[NH;+0]-c")
    for alpha, carbon, nitrogen, _, _ in mol.GetSubstructMatches(pattern):
        # Avoid proposing a bridgehead alkene in polycyclic systems.
        if any(mol.GetRingInfo().NumAtomRings(i) > 1 for i in (alpha, carbon)):
            continue
        variant = Chem.RWMol(mol)
        donor = variant.GetAtomWithIdx(alpha)
        donor.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        donor.SetNumExplicitHs(donor.GetTotalNumHs() - 1)
        variant.GetAtomWithIdx(nitrogen).SetNumExplicitHs(1)
        variant.GetBondBetweenAtoms(alpha, carbon).SetBondType(Chem.BondType.DOUBLE)
        imine = variant.GetBondBetweenAtoms(carbon, nitrogen)
        imine.SetBondType(Chem.BondType.SINGLE)
        imine.SetStereo(Chem.BondStereo.STEREONONE)
        Chem.SanitizeMol(variant)
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        yield variant.GetMol()


def tautomers(name, max_display=12, *, return_details=False, retain_stereo=False):
    """Draw unranked tautomers. Use retain_stereo to keep supplied tags where centres remain tetrahedral."""
    mol = molecule(name)
    enumerator = rdMolStandardize.TautomerEnumerator()
    # Keep supplied centres on forms where they remain tetrahedral. RDKit's
    # default can erase them merely because another enumerated form is planar.
    enumerator.SetRemoveSp3Stereo(not retain_stereo)
    structures = list(enumerator.Enumerate(mol))
    seen = {Chem.MolToSmiles(m) for m in structures}
    for variant in _enehydrazines(mol):
        key = Chem.MolToSmiles(variant)
        if key not in seen:
            seen.add(key)
            structures.append(variant)
    print("Number of tautomers:", len(structures))

    shown = structures[:max_display]
    if len(structures) > max_display:
        print(f"Showing first {max_display} of {len(structures)} tautomers.")
    image = Draw.MolsToGridImage(
        shown,
        molsPerRow=3,
        subImgSize=(250, 250),
        legends=[f"Tautomer {i + 1}" for i in range(len(shown))],
    )
    if return_details:
        stereo = ("Retaining supplied tags where possible assumes no epimerization."
                  if retain_stereo else "Potentially labile centres can lose their stereo tags.")
        return dict(image=image, smiles=[Chem.MolToSmiles(m) for m in structures],
                    note="Enumeration only; populations are not predicted. " + stereo)
    return image


def stereoisomers(name, include_assigned=True, max_display=12, *, return_details=False):
    """Enumerate tetrahedral and E/Z isomers. Details pair represented tetrahedral mirrors, preserving E/Z."""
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
    image = Draw.MolsToGridImage(
        shown,
        molsPerRow=3,
        subImgSize=(250, 250),
        legends=[f"Isomer {i + 1}" for i in range(len(shown))],
    )
    if not return_details:
        return image
    smiles = [Chem.MolToSmiles(m) for m in structures]
    represented = set(smiles)
    pairs, self_mirrors, missing = [], [], []
    for s, structure in zip(smiles, structures):
        mirror = Chem.Mol(structure)
        for atom in mirror.GetAtoms():
            if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                       Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                atom.InvertChirality()
        other = Chem.MolToSmiles(mirror)
        if other == s:
            self_mirrors.append(s)
        elif other not in represented:
            missing.append(s)
        elif s < other:
            pairs.append((s, other))
    return dict(image=image, smiles=smiles, enantiomer_pairs=pairs,
                self_mirrors=self_mirrors, unpaired=missing,
                note="Only enumerated structures are compared. Fixed assignments or enumeration limits "
                     "can exclude a mirror. No conformational or axial chirality analysis.")


def chirality(name, *, return_details=False):
    """Label tetrahedral centres. Details list (zero-based atom index, R/S or ? for unspecified)."""
    mol = molecule(name)
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True)

    for index, configuration in centres:
        mol.GetAtomWithIdx(index).SetProp("atomNote", configuration)

    print("Number of stereocentres:", len(centres))
    print("Configurations:", centres)
    image = Draw.MolToImage(mol, size=(500, 400))
    return dict(image=image, centres=centres) if return_details else image


def functional_groups(name):
    """Detect common organic functional groups and highlight matching atoms."""
    mol = molecule(name)

    groups = {label: mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
              for label, pattern in _group_patterns.items()}
    # The two oxygen sites form a single functional group at an acetal center.
    centers = {match[0] for label in ("Acetal", "Hemiacetal") for match in groups[label]}
    atoms = set()
    found = False

    for group, matches in groups.items():
        if group in ("Ether", "Alcohol"):
            matches = [match for match in matches if centers.isdisjoint(match)]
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


def hybridization(name, *, return_details=False):
    """Label hybridization. Request details for zero-based sites, ideal orbital geometry and Lewis lone pairs."""
    mol = molecule(name)
    rows = []
    geometry = {"SP": "linear", "SP2": "trigonal planar", "SP3": "tetrahedral"}
    for atom in mol.GetAtoms():
        state = str(atom.GetHybridization())
        atom.SetProp("atomNote", state)
        if not return_details:
            continue
        symbol = atom.GetSymbol()
        pairs = None
        if symbol in {"B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"}:
            free = (Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
                    - atom.GetFormalCharge() - atom.GetTotalValence() - atom.GetNumRadicalElectrons())
            if free >= 0 and free % 2 == 0:
                pairs = free // 2
        order = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()
                    if b.GetOtherAtom(atom).GetAtomicNum() not in (1, 6))
        rows.append(dict(index=atom.GetIdx(), element=symbol, hybridization=state,
                         orbital_geometry=geometry.get(state), lone_pairs=pairs,
                         hetero_bond_order=order if symbol == "C" and not atom.GetIsAromatic() else None))
    image = Draw.MolToImage(mol, size=(500, 400))
    if not return_details:
        return image
    return dict(image=image, atoms=rows,
                note="Ideal orbital arrangements, not measured angles or molecular shapes. "
                     "Lewis pairs include delocalized pairs. Carbon–heteroatom bond order "
                     "excludes aromatic carbons and is not a formal oxidation number.")


def _hetero_triene(mol, ring):
    """One neutral heteroatom closing a six-carbon triene, no external π bonds."""
    others = [a for a in ring if a.GetAtomicNum() != 6]
    if (len(ring) != 7 or len(others) != 1 or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or any(sum(b.IsInRing() and b.GetBondType() == Chem.BondType.DOUBLE
                       for b in a.GetBonds()) != 1 for a in ring if a.GetAtomicNum() == 6)):
        return None
    center = others[0]
    if any(b.GetBondType() != Chem.BondType.SINGLE for b in center.GetBonds()):
        return None
    if center.GetAtomicNum() == 5 and center.GetTotalDegree() == 3:
        return ("aromatic", "Three C=C bonds contribute 6 π electrons. Trigonal boron supplies an "
                "empty p orbital. This assumes planar overlap; RDKit highlighting can differ.")
    if center.GetAtomicNum() in (8, 16) and center.GetTotalDegree() == 2:
        return ("nonaromatic", "A planar circuit with one heteroatom lone pair would have 6 + 2 = 8 π "
                "electrons. The flexible seven-membered ring is assumed to pucker, reducing overlap.")
    return None


def _interrupted_carbon_rings(mol, rings):
    """Removing saturated carbons must break every possible perimeter."""
    if not any(b.IsInRing() and b.GetBondType() == Chem.BondType.DOUBLE for b in mol.GetBonds()):
        return False
    ring_atoms = set().union(*rings)
    saturated = []
    for i in ring_atoms:
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() != 6 or atom.GetFormalCharge() or atom.GetNumRadicalElectrons():
            return False
        if atom.GetHybridization() == Chem.HybridizationType.SP3:
            saturated.append(i)
    if not saturated:
        return False
    remaining = Chem.RWMol(mol)
    for i in sorted(saturated, reverse=True):
        remaining.RemoveAtom(i)
    return not len(Chem.GetSSSR(remaining))


def _aromatic_drawing(block, smiles):
    """Keep the editor's coordinates and explicit bond orders only for the current structure."""
    if not block:
        return None
    with Chem.rdBase.BlockLogs():
        drawn = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
        expected = Chem.MolFromSmiles(smiles)
        if drawn is None or expected is None or not drawn.GetNumConformers():
            return None
        if Chem.SanitizeMol(drawn, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^
                            Chem.SanitizeFlags.SANITIZE_SETAROMATICITY, catchErrors=True):
            return None
        check = Chem.MolFromMolBlock(block)
        if check is None:
            return None
        # A molfile can infer ring alkene geometry from the sketch even
        # when the exported SMILES leaves it open. Never infer it for the
        # analysis, or accept a conflict with explicitly supplied stereo.
        if Chem.MolToSmiles(check) != Chem.MolToSmiles(expected):
            if not check.HasSubstructMatch(expected, useChirality=True):
                return None
            for structure in (check, expected):
                for bond in structure.GetBonds():
                    if bond.IsInRing() and bond.GetBondType() == Chem.BondType.DOUBLE:
                        bond.SetStereo(Chem.BondStereo.STEREONONE)
            if Chem.MolToSmiles(check) != Chem.MolToSmiles(expected):
                return None
        for bond in drawn.GetBonds():
            if bond.IsInRing() and bond.GetBondDir() == Chem.BondDir.EITHERDOUBLE:
                bond.SetBondDir(Chem.BondDir.NONE)
                bond.SetStereo(Chem.BondStereo.STEREONONE)
    return drawn


def _aromatic_circuit(mol):
    rings = mol.GetRingInfo().AtomRings()
    label, reason = "unresolved", "Check conjugation and geometry; highlighting is a graph convention."
    if not rings:
        label, reason = "nonaromatic", "No ring."
    elif (any(len(set(r).intersection(t)) == 2 for i, r in enumerate(rings) for t in rings[:i])
          and len(Chem.GetMolFrags(mol)) == 1
          and all(5 <= len(r) <= 7 for r in rings)
          and all(mol.GetAtomWithIdx(i).GetIsAromatic() for r in rings for i in r)):
        label = "aromatic"
        reason = ("The structure contains fused rings and RDKit marks every ring atom aromatic. "
                  "This does not imply that each ring independently has a closed aromatic circuit.")
        if (len(rings) == 2 and len(rings[0]) == len(rings[1]) == 6
                and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for r in rings for i in r)):
            reason = "The fused rings share two carbons. Ten sp² carbons contribute 10 π electrons to the aromatic system."
    elif len(rings) > 1 and _interrupted_carbon_rings(mol, rings):
        label = "nonaromatic"
        reason = "Saturated sp³ carbons interrupt every possible cyclic conjugation path, including the outer perimeter."
    elif len(rings) == 1:
        ring = [mol.GetAtomWithIdx(i) for i in rings[0]]
        if (len(ring) == mol.GetNumAtoms() == 8 and Chem.GetFormalCharge(mol) == -2
                and all(a.GetAtomicNum() == 6 and a.GetTotalNumHs() == 1 and a.GetIsAromatic() for a in ring)):
            label, reason = "aromatic", "Cyclooctatetraene dianion: 8 + 2 = 10 π electrons in the planar model."
        elif any(a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
               and not a.GetFormalCharge() for a in ring):
            label, reason = "nonaromatic", "A saturated carbon interrupts cyclic conjugation."
            if any(a.GetAtomicNum() == 6 and sum(b.IsInRing() and b.GetBondType() == Chem.BondType.DOUBLE
                                                 for b in a.GetBonds()) == 2 for a in ring):
                reason += " The adjacent C=C=C bonds also use different p orbitals on their shared sp carbon."
        elif hetero := _hetero_triene(mol, ring):
            label, reason = hetero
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
    return label, reason


def aromaticity(name, *, return_details=False):
    """Highlight aromatic atoms without replacing a supplied 2D drawing or its Kekulé bonds."""
    drawing = molecule(name)
    mol = Chem.Mol(drawing)
    Chem.SanitizeMol(mol)
    atoms = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIsAromatic()]
    # SMILES with explicit single/double bonds also specify a particular
    # depiction. Use it only when atom indices still line up after parsing.
    if atoms and isinstance(name, str) and "=" in name:
        with Chem.rdBase.BlockLogs():
            explicit = Chem.MolFromSmiles(name, sanitize=False)
            if (explicit is not None and explicit.GetNumAtoms() == mol.GetNumAtoms()
                    and not any(a.GetIsAromatic() for a in explicit.GetAtoms())
                    and not Chem.SanitizeMol(explicit, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^
                                            Chem.SanitizeFlags.SANITIZE_SETAROMATICITY, catchErrors=True)):
                drawing = explicit
    fragments = Chem.GetMolFrags(mol)
    size = (500, 400)
    if len(fragments) > 1 and drawing.GetNumConformers():
        coords = drawing.GetConformer().GetPositions()
        width, height = (coords.max(axis=0) - coords.min(axis=0))[:2]
        size = (800, 400) if width > height else (500, 800)
    image = Draw.MolToImage(drawing, highlightAtoms=atoms, size=size)
    if not return_details:
        return image
    if len(fragments) > 1:
        components = []
        for fragment in Chem.GetMolFrags(mol, asMols=True):
            status, why = _aromatic_circuit(fragment)
            components.append(dict(structure=Chem.MolToSmiles(fragment), classification=status, reason=why))
        return dict(classification="unresolved", reason="Separate structures: see individual classifications.",
                    components=components, image=image, aromatic_atoms=atoms)
    label, reason = _aromatic_circuit(mol)
    return {"classification": label, "reason": reason, "image": image, "aromatic_atoms": atoms}


def partial_charges(name):
    """Compute and display Gasteiger partial charges on each atom."""
    mol = molecule(name)
    charges = _safe_gasteiger(mol)
    for atom, charge in zip(mol.GetAtoms(), charges):
        atom.SetProp("atomNote", f"{charge:+.3f}")
    return Draw.MolToImage(mol, size=(500, 400))


def _chemical_copy(name):
    """Ignore reaction bookkeeping without changing atom indices or the caller's molecule."""
    mol = molecule(name)
    if any(a.GetAtomMapNum() for a in mol.GetAtoms()):
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _face_diagram(parent, nucleus):
    """Use shared labels when distinct environments cannot be assigned to individual atoms."""
    from .spectroscopy import _signals

    hydrogen = nucleus == "H"
    if hydrogen and any(a.GetAtomicNum() == 1 for a in parent.GetAtoms()):
        return None  # The explicit isotope diagram retains its own hydrogen indices.
    table = _signals(parent, hydrogen)
    if not any(" · face " in label for label in table.environment):
        return None
    labels = {}
    kind = "hydrogen" if hydrogen else "carbon"
    print(f"Estimated {kind} environments:", len(table))
    for number, row in enumerate(table.itertuples(), 1):
        print(f"  Signal {number}: {getattr(row, nucleus)} {nucleus}")
        for i in row.atoms:
            labels.setdefault(i, []).append(str(number))
    mol = Chem.AddHs(parent) if hydrogen else Chem.Mol(parent)
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == nucleus:
            index = atom.GetNeighbors()[0].GetIdx() if hydrogen else atom.GetIdx()
            if index in labels:
                atom.SetProp("atomNote", "/".join(labels[index]))
    print("A slash lists possible assignments. The drawing does not specify which signal is downfield.")
    return Draw.MolToImage(mol, size=(600, 450) if hydrogen else (500, 400))


def carbon_nmr(name):
    """Estimate symmetry-distinct ¹³C NMR environments using canonical ranking."""
    mol = _chemical_copy(name)
    diagram = _face_diagram(mol, "C")
    if diagram is not None:
        return diagram
    from .spectroscopy import _signal_ranks
    ranks = _signal_ranks(mol)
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
    """Compute the degree of unsaturation (DBE) for one connected structure."""
    base_mol = molecule(name)
    if len(Chem.GetMolFrags(base_mol)) != 1:
        raise ValueError("Calculate unsaturation for one connected molecule at a time.")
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


def _isotope_connectivity(mol):
    copy = Chem.Mol(mol)
    Chem.RemoveStereochemistry(copy)
    return Chem.MolToSmiles(copy)


def compare_isomers(name1, name2):
    """Determine the isomeric relationship between two structures."""
    originals = [molecule(name1), molecule(name2)]
    mol1, mol2 = map(_chemical_copy, originals)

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
    elif rdMolDescriptors.CalcMolFormula(mol1, True) != rdMolDescriptors.CalcMolFormula(mol2, True):
        result = "Different isotopic composition"
    elif c1 != c2:
        result = "Constitutional isomers"
    elif _isotope_connectivity(mol1) != _isotope_connectivity(mol2):
        result = "Positional isotopomers"
    elif _has_unassigned_stereo(mol1) or _has_unassigned_stereo(mol2):
        result = "Stereoisomers or same compound (unassigned stereochemistry present)"
    elif Chem.MolToSmiles(mirror, isomericSmiles=True) == s2:
        result = "Enantiomers"
    else:
        result = "Diastereomers"

    print(result)
    return Draw.MolsToGridImage(
        originals,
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
    from .spectroscopy import _signal_ranks
    parent = _chemical_copy(name)
    diagram = _face_diagram(parent, "H")
    if diagram is not None:
        return diagram
    ranks = _signal_ranks(parent)
    mol = Chem.AddHs(parent)
    environments = {}
    counts = {}

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1 and atom.GetIsotope() in (0, 1):
            site = atom.GetNeighbors()[0] if atom.GetDegree() == 1 else atom
            rank = ranks[site.GetIdx()]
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
