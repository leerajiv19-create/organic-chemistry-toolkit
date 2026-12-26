from functools import lru_cache

from rdkit import Chem
from rdkit.Chem import Descriptors
from numbers import Integral
from IPython.display import display
from rdkit.Chem import rdChemReactions
from .core import _PUBCHEM_CACHE, _mol_label, _pubchem_smiles, _require_module, molecule
from .reactions import (
    _RETRO_TEMPLATES,
    _SYNTHESIS_ALIASES,
    coupling_library,
    protection_library,
    synthesis_library,
)
from .templates import (
    reaction_conditions,
    reaction_restrictions,
    reaction_selectivity_notes,
    reaction_stereochemistry,
)


def validate_reactions():
    """Validate every SMARTS reaction template across synthesis, coupling, and protection libraries."""
    errors = []
    warnings = []

    libraries = {
        "synthesis": synthesis_library,
        "coupling": coupling_library,
        "protection": protection_library,
    }

    for library_name, library in libraries.items():
        for name, smarts in library.items():
            try:
                rxn = rdChemReactions.ReactionFromSmarts(smarts)
                if rxn is None:
                    errors.append((library_name, name, "ReactionFromSmarts returned None"))
                    continue
                w, e = rxn.Validate()
                if e:
                    errors.append((library_name, name, e))
                if w:
                    warnings.append((library_name, name, w))
            except Exception as exc:
                errors.append((library_name, name, str(exc)))

    print("Errors:", len(errors))
    print("Warnings:", len(warnings))
    for error in errors:
        print("ERROR:", error)
    for warning in warnings:
        print("WARNING:", warning)

    return errors, warnings


def reaction_info(reaction):
    """Display SMARTS template, reagents, selectivity, stereochemistry, and incompatibilities."""
    canonical = _SYNTHESIS_ALIASES.get(reaction, reaction)
    libraries = {
        **synthesis_library,
        **coupling_library,
        **protection_library,
    }

    if canonical not in libraries:
        matches = [name for name in sorted(libraries) if reaction.lower() in name.lower()]
        print(f"Reaction {reaction!r} not found.")
        if matches:
            print("Did you mean:", ", ".join(matches[:10]))
        return

    category = (
        "Protection"
        if canonical in protection_library
        else "Coupling (2 reactants)" if canonical in coupling_library else "Synthesis (1 reactant)"
    )
    if canonical != reaction:
        print(f"Reaction: {canonical} (alias for {reaction!r})")
    else:
        print("Reaction:", canonical)
    print("Category:", category)
    print("SMARTS:", libraries[canonical])
    print("Reagents:", reaction_conditions.get(canonical, "Not documented"))
    stereo = reaction_stereochemistry.get(canonical)
    if stereo:
        print("Stereochemistry:", stereo)
    selectivity = reaction_selectivity_notes.get(canonical)
    if selectivity:
        print("Regioselectivity:", selectivity)
    restrictions = reaction_restrictions.get(canonical)
    if restrictions:
        print("Incompatible groups:", ", ".join(restrictions))
    retro_hits = [label for label, _, fwd, _ in _RETRO_TEMPLATES if fwd == canonical]
    if retro_hits:
        print("Retrosynthesis:", "; ".join(dict.fromkeys(retro_hits)))


@lru_cache(maxsize=256)
def _restriction_query(smarts):
    return Chem.MolFromSmarts(smarts)


def reaction_allowed(mol, reaction, verbose=False):
    """Check whether a molecule passes documented functional-group compatibility rules."""
    if isinstance(mol, str):
        mol = molecule(mol)

    canonical = _SYNTHESIS_ALIASES.get(reaction, reaction)
    return _input_allowed(mol, canonical, 0, verbose)


def _input_restrictions(reaction, slot):
    restrictions = reaction_restrictions.get(reaction, {})
    if reaction == "Friedel-Crafts acylation" and slot == 1:
        # The aroyl chloride is the electrophile, not the ring undergoing
        # substitution. Keep Lewis-base and additional carbonyl exclusions.
        restrictions = restrictions.copy()
        restrictions.pop("multiple deactivating halides on one ring")
        restrictions.pop("deactivating aryl carbonyl")
        restrictions["additional aryl carbonyl"] = "c[CX3;!$(C(=O)Cl)](=O)"
        restrictions["multiple acid chlorides"] = "C(=O)Cl.C(=O)Cl"
    return restrictions


def _input_allowed(mol, reaction, slot, verbose=False):
    for group, smarts in _input_restrictions(reaction, slot).items():
        if mol.HasSubstructMatch(_restriction_query(smarts)):
            if verbose:
                print(f"{reaction} blocked: contains {group}")
            return False
    return True


def list_reactions(search=None):
    """List available reaction templates grouped by library, with optional substring filter."""
    libraries = {
        "Synthesis": {k: v for k, v in synthesis_library.items() if k not in protection_library},
        "Coupling": coupling_library,
        "Protection": protection_library,
    }

    for category, library in libraries.items():
        matched = [name for name in sorted(library) if search is None or search.lower() in name.lower()]
        if search is not None and not matched:
            continue
        print(f"\n{category.upper()}")
        print("=" * 45)
        for name in matched:
            print(name)

    unique = set()
    for library in libraries.values():
        unique.update(library)

    print("\nTotal unique reaction names:", len(unique))


def compound_data(name):
    """Fetch and cache (pubchempy.Compound, PUG-View JSON) for a name, CID, SMILES, or Mol."""
    pcp = _require_module("pubchempy", "%pip install pubchempy requests")
    requests = _require_module("requests", "%pip install pubchempy requests")

    if isinstance(name, Chem.Mol):
        smiles = Chem.MolToSmiles(name, isomericSmiles=True)
        cache_key = ("smiles", smiles)
        lookup = ("smiles", smiles)
    elif isinstance(name, Integral) and not isinstance(name, bool):
        cid = int(name)
        if cid <= 0:
            raise ValueError("PubChem CID must be positive.")
        cache_key = ("cid", cid)
        lookup = ("cid", cid)
    elif isinstance(name, str):
        text = name.strip()
        if not text:
            raise ValueError("Compound identifier cannot be empty.")
        with Chem.rdBase.BlockLogs():
            is_smiles = Chem.MolFromSmiles(text) is not None
        if is_smiles:
            cache_key = ("smiles", text)
            lookup = ("smiles", text)
        else:
            cache_key = ("name", text.lower())
            lookup = ("name", text)
    else:
        raise TypeError("Pass a compound name, SMILES string, positive CID, or RDKit Mol.")

    if cache_key in _PUBCHEM_CACHE:
        return _PUBCHEM_CACHE[cache_key]

    kind, value = lookup
    if kind == "cid":
        compound = pcp.Compound.from_cid(value)
    else:
        compounds = pcp.get_compounds(value, kind)
        if not compounds:
            raise ValueError(f"Compound {value!r} not found on PubChem.")
        compound = compounds[0]

    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{compound.cid}/JSON"
    response = requests.get(url, timeout=30)
    if response.status_code == 404:
        data = {}
    else:
        response.raise_for_status()
        data = response.json()

    _PUBCHEM_CACHE[cache_key] = (compound, data)
    return compound, data


def pubchem_section(data, heading):
    """Recursively extract unique text and numeric values under a PUG-View TOCHeading."""
    results = []

    def search(obj):
        if isinstance(obj, dict):
            if obj.get("TOCHeading", "").lower() == heading.lower():
                for info in obj.get("Information", []):
                    value = info.get("Value", {})
                    for item in value.get("StringWithMarkup", []):
                        text = item.get("String")
                        if text and text not in results:
                            results.append(text)
                    if "Number" in value:
                        numbers = value["Number"]
                        unit = value.get("Unit", "")
                        for number in numbers:
                            text = f"{number} {unit}".strip()
                            if text not in results:
                                results.append(text)
            for value in obj.values():
                search(value)
        elif isinstance(obj, list):
            for item in obj:
                search(item)

    search(data)
    return results


def physical_properties(name, max_entries=3):
    """Display experimental PubChem properties alongside calculated RDKit descriptors."""
    pd = _require_module("pandas", "%pip install pandas")

    compound, data = compound_data(name)
    smiles = _pubchem_smiles(compound)
    mol = Chem.MolFromSmiles(smiles) if smiles else None

    def get_property(heading):
        values = pubchem_section(data, heading)
        return "\n".join(values[:max_entries]) if values else "Not available"

    label = name.title() if isinstance(name, str) else _mol_label(name)
    properties = {
        "Compound": label,
        "IUPAC name": compound.iupac_name,
        "PubChem CID": compound.cid,
        "CAS number": get_property("CAS"),
        "Molecular formula": compound.molecular_formula,
        "Molar mass (g/mol)": compound.molecular_weight,
        "Exact mass (Da)": round(Descriptors.ExactMolWt(mol), 4) if mol is not None else "Not available",
        "Physical description": get_property("Physical Description"),
        "Colour": get_property("Color/Form"),
        "Odour": get_property("Odor"),
        "Melting point": get_property("Melting Point"),
        "Boiling point": get_property("Boiling Point"),
        "Density": get_property("Density"),
        "Water solubility": get_property("Solubility"),
        "Vapour pressure": get_property("Vapor Pressure"),
        "Flash point": get_property("Flash Point"),
        "Autoignition temperature": get_property("Autoignition Temperature"),
        "Refractive index": get_property("Refractive Index"),
        "Viscosity": get_property("Viscosity"),
        "pKa": get_property("Dissociation Constants"),
        "Calculated LogP": round(Descriptors.MolLogP(mol), 3) if mol is not None else "Not available",
        "Polar surface area (Å²)": (
            round(Descriptors.TPSA(mol), 3) if mol is not None else "Not available"
        ),
        "Hydrogen bond donors": Descriptors.NumHDonors(mol) if mol is not None else "Not available",
        "Hydrogen bond acceptors": (
            Descriptors.NumHAcceptors(mol) if mol is not None else "Not available"
        ),
        "Source": f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}",
    }

    df = pd.DataFrame(properties.items(), columns=["Property", "Value"])
    display(
        df.style.hide(axis="index")
        .set_properties(**{"text-align": "left", "white-space": "pre-wrap"})
        .set_table_styles([{"selector": "th", "props": [("text-align", "left")]}])
    )
    return df


def sds(name, max_entries=3):
    """Build a 16-section Safety Data Sheet summary from PubChem PUG-View data."""
    pd = _require_module("pandas", "%pip install pandas")
    compound, data = compound_data(name)

    def get_section(*headings):
        values = []
        for heading in headings:
            for value in pubchem_section(data, heading):
                if value not in values:
                    values.append(value)
        if not values:
            return "Not available — consult supplier SDS"
        return "\n\n".join(values[:max_entries])

    label = name.title() if isinstance(name, str) else _mol_label(name)
    sections = {
        "1. Identification": f"Compound: {label}\nIUPAC name: {compound.iupac_name}\nPubChem CID: {compound.cid}",
        "2. Hazard identification": get_section("GHS Classification"),
        "3. Composition / ingredients": (
            f"Formula: {compound.molecular_formula}\n"
            f"Molar mass: {compound.molecular_weight} g/mol\n"
            f"CAS: {get_section('CAS')}"
        ),
        "4. First-aid measures": get_section("First Aid", "First Aid Measures"),
        "5. Fire-fighting measures": get_section(
            "Fire Fighting", "Fire Fighting Measures", "Suitable Extinguishing Media"
        ),
        "6. Accidental release measures": get_section(
            "Spillage Disposal", "Cleanup Methods", "Accidental Release Measures"
        ),
        "7. Handling and storage": get_section(
            "Safe Storage", "Storage Conditions", "Handling and Storage"
        ),
        "8. Exposure controls / PPE": get_section(
            "Personal Protective Equipment", "Exposure Limits", "Occupational Exposure Limits"
        ),
        "9. Physical and chemical properties": "\n".join(
            [
                "Appearance: " + get_section("Physical Description"),
                "Melting point: " + get_section("Melting Point"),
                "Boiling point: " + get_section("Boiling Point"),
                "Flash point: " + get_section("Flash Point"),
                "Density: " + get_section("Density"),
            ]
        ),
        "10. Stability and reactivity": get_section(
            "Stability/Shelf Life", "Reactive Group", "Reactivity Profile", "Incompatible Materials"
        ),
        "11. Toxicological information": get_section(
            "Toxicity Summary", "Acute Effects", "Human Toxicity Excerpts", "Non-Human Toxicity Excerpts"
        ),
        "12. Ecological information": get_section("Ecotoxicity", "Environmental Fate", "Biodegradation"),
        "13. Disposal considerations": get_section("Disposal Methods", "Waste Disposal"),
        "14. Transport information": get_section(
            "DOT Emergency Guidelines", "UN Number", "Transport Information"
        ),
        "15. Regulatory information": get_section("Regulatory Information", "Federal Regulations"),
        "16. Other information": (
            "Automatically generated PubChem summary.\n"
            "Not an official manufacturer SDS.\n"
            f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}#section=Safety-and-Hazards"
        ),
    }

    df = pd.DataFrame(sections.items(), columns=["SDS Section", "Information"])
    display(
        df.style.hide(axis="index").set_properties(
            **{"text-align": "left", "white-space": "pre-wrap", "vertical-align": "top"}
        )
    )
    return df


def safety_table(name, max_entries=3):
    """Display a concise GHS hazard, PPE, storage, and disposal summary table."""
    pd = _require_module("pandas", "%pip install pandas")
    compound, data = compound_data(name)

    def get(*headings):
        values = []
        for heading in headings:
            for value in pubchem_section(data, heading):
                if value not in values:
                    values.append(value)
        if not values:
            return "Not available — consult SDS"
        return "\n".join(values[:max_entries])

    label = name.title() if isinstance(name, str) else _mol_label(name)
    safety = {
        "Compound": label,
        "Formula": compound.molecular_formula,
        "CAS number": get("CAS"),
        "GHS classification": get("GHS Classification"),
        "Signal word": get("Signal"),
        "Hazard statements": get("GHS Hazard Statements"),
        "Precautionary statements": get("Precautionary Statement Codes"),
        "Personal protective equipment": get("Personal Protective Equipment"),
        "First aid": get("First Aid", "First Aid Measures"),
        "Storage": get("Safe Storage", "Storage Conditions"),
        "Disposal": get("Disposal Methods"),
        "Source": f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}#section=Safety-and-Hazards",
    }

    df = pd.DataFrame(safety.items(), columns=["Safety Property", "Information"])
    display(
        df.style.hide(axis="index").set_properties(**{"text-align": "left", "white-space": "pre-wrap"})
    )
    return df


def physical_properties_table(names):
    """Build a side-by-side comparison table of PubChem physical properties."""
    pd = _require_module("pandas", "%pip install pandas")
    rows = []

    for name in names:
        compound, data = compound_data(name)

        def get(heading):
            values = pubchem_section(data, heading)
            return values[0] if values else "Not available"

        label = name.title() if isinstance(name, str) else _mol_label(name)
        rows.append(
            {
                "Compound": label,
                "Formula": compound.molecular_formula,
                "Molar mass (g/mol)": compound.molecular_weight,
                "Melting point": get("Melting Point"),
                "Boiling point": get("Boiling Point"),
                "Density": get("Density"),
                "Solubility": get("Solubility"),
                "Source": f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}",
            }
        )

    df = pd.DataFrame(rows)
    display(
        df.style.hide(axis="index").set_properties(**{"text-align": "left", "white-space": "pre-wrap"})
    )
    return df


def list_libraries(name=None, details=False):
    """List all *_library dictionaries currently loaded in the package."""
    import organic_chemistry_toolkit as api

    libraries = {
        key: value
        for key, value in vars(api).items()
        if key.endswith("_library") and isinstance(value, dict)
    }

    total = 0
    for key, library in sorted(libraries.items()):
        if name is not None and name.lower() not in key.lower():
            continue

        print(f"\n{key.upper()}")
        print("=" * 55)
        for i, entry in enumerate(sorted(library), 1):
            print(f"{i:3}. {entry}")
            if details:
                print(f"     {library[entry]}")

        print(f"\nEntries: {len(library)}")
        total += len(library)

    print("\n" + "=" * 55)
    print("Total entries:", total)
