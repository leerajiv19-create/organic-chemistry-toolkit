"""Offline, whole-label interpretation before prediction and inventory audit."""

import re

from rdkit import Chem

from ._pair_paths import _PAIR

_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉−–", "0123456789--")


def _text(value):
    return " ".join(value.translate(_SUBSCRIPTS).split()).casefold()


_LABELS = {
    "Mg then H2O": "Mg then water", "H2/Pd": "H2/Pd-C",
    "CH3OH": "MeOH", "CH3CH2OH": "EtOH", "C2H5OH": "EtOH",
    "Me2NH": "dimethylamine", "(CH3)2NH": "dimethylamine",
    "phosphorus tribromide": "PBr3", "manganese dioxide": "MnO2",
    "diisobutylaluminum hydride": "DIBAL-H", "diisobutylaluminium hydride": "DIBAL-H",
    "p-toluenesulfonyl chloride": "TsCl", "m-chloroperoxybenzoic acid": "mCPBA",
    "3-chloroperoxybenzoic acid": "mCPBA", "sodium iodide in acetone": "NaI/acetone",
    "sodium iodide/acetone": "NaI/acetone", "hydrogen, palladium on carbon": "H2/Pd-C",
    "H2, Pd/C": "H2/Pd-C", "H2, Pt/C": "H2/Pt-C",
    "O3 then dimethyl sulfide": "O3/Me2S", "ozone then dimethyl sulfide": "O3/Me2S",
    "ozone then hydrogen peroxide": "O3/H2O2", "O3 then H2O2": "O3/H2O2",
    "BH3/THF then H2O2/NaOH": "BH3", "BH3·THF then H2O2/NaOH": "BH3",
    "Dess-Martin periodinane": "DMP", "Dess Martin periodinane": "DMP",
    "thionyl chloride": "SOCl2", "thionyl chloride, pyridine": "SOCl2/pyridine",
}
_SOLVENTS = {
    "CH3OH": "MeOH", "methanol": "MeOH", "CH3CH2OH": "EtOH", "C2H5OH": "EtOH",
    "ethanol": "EtOH", "tetrahydrofuran": "THF", "dry tetrahydrofuran": "dry THF",
    "dimethyl sulfoxide": "DMSO", "dimethyl sulfoxide (DMSO)": "DMSO",
    "dimethylformamide": "DMF", "N,N-dimethylformamide": "DMF",
    "H2O": "water", "CH2Cl2": "DCM", "dichloromethane": "DCM", "Et2O": "ether",
    "diethyl ether": "ether",
}
_LABELS = {_text(k): v for k, v in _LABELS.items()}
_SOLVENTS = {_text(k): v for k, v in _SOLVENTS.items()}


def _salts():
    """Pair only supported counterions with an entire, identified anion."""
    result = {}
    for symbol, metal in (("Na", "sodium"), ("K", "potassium")):
        for key, name, prefix, suffix in (
            ("NaOMe", "methoxide", ("OMe", "OCH3"), ("MeO", "CH3O")),
            ("NaOEt", "ethoxide", ("OEt", "OC2H5", "OCH2CH3"), ("EtO", "C2H5O", "CH3CH2O")),
            ("NaOPr", "n-propoxide", ("OnPr", "OCH2CH2CH3"), ("nPrO", "CH3CH2CH2O")),
            (symbol + "OtBu", "tert-butoxide", ("OtBu", "OC(CH3)3"), ("tBuO", "(CH3)3CO")),
            ("NaOAc", "acetate", ("OAc", "OC(=O)CH3"), ("AcO", "CH3COO", "CH3CO2")),
            ("NaSMe", "methanethiolate", ("SMe", "SCH3"), ("MeS", "CH3S")),
            ("NaSPh", "thiophenolate", ("SPh", "SC6H5"), ("PhS", "C6H5S")),
            ("NaSH", "hydrosulfide", ("SH", "HS"), ()),
            ("NaN3", "azide", ("N3",), ()),
            ("NaCl", "chloride", ("Cl",), ()),
            ("NaCN", "cyanide", ("CN",), ()),
            ("NaOH", "hydroxide", ("OH",), ()),
        ):
            result[f"{metal} {name}"] = key
            for part in prefix:
                result[_text(symbol + part)] = key
            for part in suffix:
                result[_text(part + symbol)] = key
    return result


_SALTS = _salts()
_GROUPS = {
    "C": ("methyl", "Me", "CH3"),
    "CC": ("ethyl", "Et", "C2H5", "CH3CH2"),
    "CCC": ("n-propyl", "nPr", "CH3CH2CH2"),
    "CC(C)": ("isopropyl", "iPr", "(CH3)2CH"),
    "CCCC": ("n-butyl", "nBu", "CH3CH2CH2CH2"),
    "CC(C)(C)": ("tert-butyl", "tBu", "(CH3)3C"),
    "c1ccccc1": ("phenyl", "Ph", "C6H5"),
    "c1ccccc1C": ("benzyl", "Bn", "C6H5CH2"),
    "C=C": ("vinyl", "CH2=CH"),
    "C=CC": ("allyl", "CH2=CHCH2"),
}


def _organic_salts():
    """Retain the actual donor when there is no dedicated small-anion profile."""
    result = {}
    for fragment, (name, *spellings) in _GROUPS.items():
        if "=" in fragment or "c" in fragment:
            continue
        for atom, ending in (("O", "oxide"), ("S", "thiolate")):
            anion = fragment + f"[{atom}-]"
            for symbol, metal in (("Na", "sodium"), ("K", "potassium")):
                # Alkoxide names drop -yl. Use alkanethiolate names for linear chains.
                stem = name.removesuffix("yl")
                if atom == "O":
                    result[f"{metal} {stem}{ending}"] = anion
                elif "(" not in fragment:
                    result[f"{metal} {stem}ane{ending}"] = anion
                for part in spellings:
                    result[_text(part + atom + symbol)] = anion
                    if not part.startswith(("CH", "(")):
                        result[_text(symbol + atom + part)] = anion
    return result


_ORGANIC_SALTS = _organic_salts()


def _donors():
    result = {}
    for fragment, (long_name, *spellings) in _GROUPS.items():
        result[long_name + "lithium"] = ("RLi", fragment + "[Li]")
        for group in spellings:
            result[_text(group + "Li")] = ("RLi", fragment + "[Li]")
        for halogen, name in (("Cl", "chloride"), ("Br", "bromide"), ("I", "iodide")):
            pair = ("Grignard", fragment + "[Mg]" + halogen)
            result[long_name + "magnesium " + name] = pair
            result[long_name + " magnesium " + name] = pair
            for group in spellings:
                result[_text(group + "Mg" + halogen)] = pair
    for group, carbon in (("Me", "C"), ("Et", "CC"), ("CH3", "C"), ("C2H5", "CC")):
        pair = ("Gilman", carbon + "[Cu-]" + carbon)
        result[_text(f"({group})2CuLi")] = pair
        if group in {"Me", "Et"}:
            result[_text(f"{group}2CuLi")] = pair
    return result


_DONORS = _donors()
_ALKYL_HALIDES = {
    "mei": "CI", "ch3i": "CI", "iodomethane": "CI", "methyl iodide": "CI",
    "etbr": "CCBr", "bromoethane": "CCBr", "ethyl bromide": "CCBr",
    "1-bromopropane": "CCCBr", "n-prbr": "CCCBr", "1-bromobutane": "CCCCBr",
    "1-iodopropane": "CCCI", "1-iodobutane": "CCCCI",
}
_LDA = "LDA then alkyl halide then water"
_PARTNER_KEYS = {
    "rmgx": "Grignard", "grignard": "Grignard", "rli": "RLi",
    "organolithium": "RLi", "gilman": "Gilman", "r2culi": "Gilman",
    "primary amine/h+": "primary amine/H+", "secondary amine/h+": "secondary amine/H+",
    "alkylamine/snar": "alkylamine/SNAr",
}
_AMINES = {
    "methylamine": "CN", "menh2": "CN", "ch3nh2": "CN",
    "ethylamine": "CCN", "etnh2": "CCN", "ch3ch2nh2": "CCN",
    "dimethylamine": "CNC", "me2nh": "CNC", "(ch3)2nh": "CNC",
    "diethylamine": "CCNCC", "et2nh": "CCNCC", "(c2h5)2nh": "CCNCC",
    "pyrrolidine": "N1CCCC1", "piperidine": "N1CCCCC1",
}


def _partner(key, second):
    if not isinstance(second, str):
        return second
    label = _text(second)
    if _text(key) == _text(_LDA):
        return _ALKYL_HALIDES.get(label, second)
    if _text(key) in {_PAIR, "alkoxide/ots"} and label in _ORGANIC_SALTS:
        return _ORGANIC_SALTS[label]
    if label in _DONORS:
        kind, structure = _DONORS[label]
        if kind == "Gilman" and _text(key) in {"gilman then h3o+", "r2culi then h3o+"}:
            return structure
        if kind != key and not (kind == "Grignard" and _text(key) in {
                "1 equiv grignard", "1 equivalent grignard", "grignard (1 equiv, acid quench)"}):
            raise ValueError("Conflicting reagent and second partner.")
        return structure
    if key in {"primary amine/H+", "secondary amine/H+", "alkylamine/SNAr", "aza-Michael"}:
        return _AMINES.get(label, second)
    return second


def _identity(value):
    if isinstance(value, Chem.Mol):
        return Chem.MolToSmiles(value)
    if isinstance(value, str):
        options = Chem.SmilesParserParams()
        options.parseName = options.allowCXSMILES = False
        with Chem.rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(value.strip(), options)
        if mol is not None:
            return Chem.MolToSmiles(mol)
    return None


_INORGANIC_SALTS = {
    _identity("[Na+].[BH4-]"): "NaBH4",
    _identity("[Li+].[AlH4-]"): "LiAlH4",
    _identity("[Na+].[NH2-]"): "NaNH2",
}
_DONOR_GRAPHS = {_identity(s): (key, s) for key, s in set(_DONORS.values())}


def _medium(value):
    return _SOLVENTS.get(_text(value), value) if isinstance(value, str) else value


def _donor_label(label):
    workup = r"(?:h3o\+|h2o|aqueous workup)"
    match = re.fullmatch(rf"1\)\s*(.+?),?\s+2\)\s*{workup}", label)
    if not match:
        match = re.fullmatch(rf"(.+?)(?: then |/){workup}", label)
    return _DONORS.get(match[1] if match else label)


def _interpret(reagent, second, solvent, substrate=None):
    """Resolve explicit labels only; leave unknown labels for strict profile lookup."""
    if not isinstance(reagent, str):
        return reagent, second, solvent, []
    label = _text(reagent)
    notes = []
    if label == "h2/pd":
        notes.append("Using the supported Pd/C surface model for H2/Pd; the support was not specified.")
    solvent = _medium(solvent)
    embedded = re.fullmatch(r"(.+?) in (.+)", label)
    if not embedded:
        compact = re.fullmatch(r"([^/,]+)[/,]\s*(.+)", label)
        if compact and (compact[1] in _SALTS or compact[1] in _ORGANIC_SALTS):
            embedded = compact
    if embedded and embedded[2] in {*_SOLVENTS, "thf", "dry thf", "dcm", "dmf", "dmso",
                                    "ether", "dry ether", "meoh", "etoh", "water", "pyridine"}:
        label, stated = embedded.groups()
        medium = _medium(stated)
        if solvent and _text(solvent) != _text(medium):
            raise ValueError("Conflicting solvent labels.")
        solvent = medium
        notes.append(f"Explicit reaction medium: {medium}.")
    donor = _donor_label(label)
    enone = False
    if substrate is not None and (label in _AMINES or (donor and donor[0] == "Gilman")):
        from .core import molecule
        from ._enone_addition import _acceptor
        enone = _acceptor(molecule(substrate)) is not None
    implicit = None
    amount = re.fullmatch(r"1\s*equiv(?:alent)?\.?\s+(.+)", label)
    alkylation = re.fullmatch(r"lda then (.+) then (?:water|h2o|aqueous workup)", label)
    if label == "zn" and _text(solvent) in {"acoh", "hoac", "acetic acid", "ch3cooh"}:
        key = "Zn/AcOH"
    elif alkylation and alkylation[1] in _ALKYL_HALIDES:
        key, implicit = _LDA, _ALKYL_HALIDES[alkylation[1]]
    elif amount and _DONORS.get(amount[1], ("",))[0] == "Grignard":
        from ._excess import _QUENCH
        key, implicit = _QUENCH, _DONORS[amount[1]][1]
        notes.append("One equivalent: testing carboxylic acid neutralization before workup only.")
    elif enone and label in _AMINES:
        key, implicit = "aza-Michael", _AMINES[label]
    elif label in {"menh2", "ch3nh2", "methylamine", "aniline", "phnh2", "cyclohexanol"}:
        key = "acyl chloride + nucleophile"
        implicit = {"aniline": "Nc1ccccc1", "phnh2": "Nc1ccccc1",
                    "cyclohexanol": "OC1CCCCC1"}.get(label, "CN")
        notes.append("Neutral partner: acid chloride substitution assumes acid scavenging; ester aminolysis may need heat.")
    elif donor:
        key, implicit = donor
        if enone and key == "Gilman" and label.endswith("h3o+"):
            key = "Gilman then H3O+"
    elif label.endswith("/h+") and label[:-3] in _AMINES:
        implicit = _AMINES[label[:-3]]
        key = "primary amine/H+" if implicit.endswith("N") else "secondary amine/H+"
    elif label in _SALTS:
        key = _SALTS[label]
        if label != _text(key):
            notes.append(f"{reagent}: using the {key} anion model; no counterion preference inferred.")
        if label in {"kcn", "potassium cyanide"}:
            key = "KCN"  # prediction adds its cyanide-specific explanation
    elif label in _ORGANIC_SALTS:
        key, implicit = _PAIR, _ORGANIC_SALTS[label]
        notes.append(f"{reagent}: counterion omitted; the complete donor graph is retained.")
    else:
        # Preserve case-sensitive graph labels for the ionic SMILES interpreter.
        original = reagent.translate(_SUBSCRIPTS)
        if notes:
            original = re.split(r"\s+in\s+", original, flags=re.IGNORECASE)[0]
        key = _LABELS.get(label, original)
        if "[" in original and "." in original:
            key = _INORGANIC_SALTS.get(_identity(original), key)
        elif any(metal in original for metal in ("[Mg]", "[Li]", "[Cu-]")):
            graph = _identity(original)
            if graph is not None and graph in _DONOR_GRAPHS:
                key, implicit = _DONOR_GRAPHS[graph]
    canonical = _PARTNER_KEYS.get(_text(key), key)
    resolved = _partner(canonical, second)
    if implicit is not None:
        if resolved is not None and _identity(resolved) != _identity(implicit):
            raise ValueError("Conflicting second partner: reagent already specifies a structure.")
        resolved = implicit
    if implicit is not None or resolved is not second:
        detail = " Using the profile's workup model." if canonical in {"Grignard", "RLi"} else ""
        notes.append(f"Explicit partner for {canonical}: {resolved}.{detail}")
    return key, resolved, solvent, notes
