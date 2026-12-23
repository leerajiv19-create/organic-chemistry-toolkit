"""Offline, whole-label interpretation before prediction and inventory audit."""

import re

from rdkit import Chem

from ._condition_stages import _BARE_SURFACES, _amount, _component, _equivalents, _match, _ordered, _stages
from ._carbonyl_names import _carbonyl, _STEMS
from ._site_reasoning import _GRIGNARD, _ORGANOLITHIUM
from ._pair_paths import _PAIR

_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉−–⁻⁺", "0123456789---+")


def _text(value):
    return " ".join(value.translate(_SUBSCRIPTS).split()).casefold()


_LABELS = {
    "H2/Pd": "H2/Pd-C",
    "CH3OH": "MeOH", "CH3CH2OH": "EtOH", "C2H5OH": "EtOH",
    "Me2NH": "dimethylamine", "(CH3)2NH": "dimethylamine",
    "phosphorus tribromide": "PBr3", "manganese dioxide": "MnO2",
    "diisobutylaluminum hydride": "DIBAL-H", "diisobutylaluminium hydride": "DIBAL-H",
    "p-toluenesulfonyl chloride": "TsCl", "m-chloroperoxybenzoic acid": "mCPBA",
    "3-chloroperoxybenzoic acid": "mCPBA",
    "Dess-Martin periodinane": "DMP", "Dess Martin periodinane": "DMP",
    "thionyl chloride": "SOCl2",
}
_SOLVENTS = {
    "ethyl acetate": "etoac",
    "CH3OH": "MeOH", "methanol": "MeOH", "CH3CH2OH": "EtOH", "C2H5OH": "EtOH",
    "ethanol": "EtOH", "tetrahydrofuran": "THF", "dry tetrahydrofuran": "dry THF",
    "dimethyl sulfoxide": "DMSO", "dimethyl sulfoxide (DMSO)": "DMSO",
    "dimethylformamide": "DMF", "N,N-dimethylformamide": "DMF",
    "H2O": "water", "aq": "water", "aq.": "water", "CH2Cl2": "DCM", "dichloromethane": "DCM", "Et2O": "ether",
    "diethyl ether": "ether", "dry diethyl ether": "dry ether",
    "tBuOH": "tBuOH", "tert-butanol": "tBuOH",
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
    "c1ccccc1CC": ("phenethyl", "PhCH2CH2", "C6H5CH2CH2"),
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


_ALKYL_STEMS = _STEMS[2:]


def _donors():
    result = {}
    groups = dict(_GROUPS)
    # Expand explicit chain lengths once. Molecular formula alone does
    # not identify a branched isomer or the carbon bonded to the metal.
    for length, stem in enumerate(_ALKYL_STEMS, 3):
        fragment = "C" * length
        groups[fragment] = (*groups.get(fragment, ("n-" + stem + "yl",)),
                            "CH3(CH2)" + str(length-1), "CH3" + "CH2" * (length-1))
        if length <= 8:
            groups["C1" + "C" * (length-1) + "1"] = ("cyclo" + stem + "yl",)
    for fragment, (long_name, *spellings) in groups.items():
        names = {long_name, long_name.removeprefix("n-")}
        spellings += [s[0] + "-" + s[1:] for s in spellings if re.fullmatch(r"[nit](?:Pr|Bu)", s)]
        for name in names:
            result[name + "lithium"] = ("RLi", fragment + "[Li]")
        for group in spellings:
            result[_text(group + "Li")] = ("RLi", fragment + "[Li]")
        for halogen, name in (("Cl", "chloride"), ("Br", "bromide"), ("I", "iodide")):
            pair = ("Grignard", fragment + "[Mg]" + halogen)
            for alkyl in names:
                result[alkyl + "magnesium " + name] = pair
                result[alkyl + " magnesium " + name] = pair
            for group in spellings:
                result[_text(group + "Mg" + halogen)] = pair
    for group, carbon in (("Me", "C"), ("Et", "CC"), ("CH3", "C"), ("C2H5", "CC")):
        pair = ("Gilman", carbon + "[Cu-]" + carbon)
        result[_text(f"({group})2CuLi")] = pair
        if group in {"Me", "Et"}:
            result[_text(f"{group}2CuLi")] = pair
    return result


_DONORS = _donors()
_FLUOROALKENE = {"3,3,3-trifluoroprop-1-ene", "3,3,3-trifluoropropene",
                 "3,3,3-trifluoro-1-propene", "ch2=chcf3", "cf3ch=ch2"}
_ALKYL_HALIDES = {
    "mei": "CI", "ch3i": "CI", "iodomethane": "CI", "methyl iodide": "CI",
    "etbr": "CCBr", "bromoethane": "CCBr", "ethyl bromide": "CCBr",
    "1-bromopropane": "CCCBr", "n-prbr": "CCCBr", "1-bromobutane": "CCCCBr",
    "1-iodopropane": "CCCI", "1-iodobutane": "CCCCI",
}
for _chain in ("C", "CC", "CCC", "CCCC"):
    for _halogen in ("Br", "I"):
        _ALKYL_HALIDES["ch3" + "ch2" * (len(_chain) - 1) + _halogen.lower()] = _chain + _halogen


def _ion_pair(label):
    """Require exactly one monovalent alkali ion and one known anion."""
    # N≡C⁻ written with the negative carbon next to the alkali cation.
    if cyanide := re.fullmatch(r"n(?:≡|#)?c-\s*(na|k)\+", label):
        return cyanide[1] + "cn"
    label = re.sub(r"^(na|k)\+\s*-([a-z0-9()]+)$", r"\1+\2-", label)
    pair = re.fullmatch(r"(?:(na|k)\+\s*([a-z0-9()]+)-|([a-z0-9()]+)-\s*(na|k)\+)", label)
    if pair:
        metal = pair[1] or pair[4]
        ion = pair[2] or pair[3]
        for salt in (ion + metal, metal + ion):
            if salt in _SALTS or salt in _ORGANIC_SALTS:
                return salt
    return label


def _transfer_stage(stages):
    """One transfer partner and optional ether, followed by a separate quench."""
    if len(stages) != 2 or stages[1] not in {
            ("h3o+",), ("h2o",), ("mild acid",), ("aqueous workup",), ("workup",),
            ("h2o", "hcl"), ("h+", "h2o"), ("h2o", "h3o+"), ("dilute h3o+",),
            ("h2o mild", "hcl"), ("h2o (mild)", "hcl"), ("h2o", "mild hcl"),
            ("aqueous hcl",), ("dilute aqueous hcl",), ("h2o", "hcl", "mild"), ("nh4cl(aq)",)}:
        return None
    solvents = [t for t in stages[0] if t in {"ether", "dry ether", "thf", "dry thf"}]
    partners = [t for t in stages[0] if t not in solvents]
    if len(partners) == 1 and len(solvents) <= 1:
        return partners[0], solvents[0] if solvents else ""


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

_PRIMARY_ALCOHOLS = {
    label: "C" * length + "O"
    for length, stem in enumerate(("prop", "but", "pent", "hex", "hept", "oct"), 3)
    for label in (f"1-{stem}anol", f"{stem}an-1-ol", f"n-{stem}anol")
}


def _amine_name(label):
    if label in _AMINES:
        return _AMINES[label]
    match = re.fullmatch(r"\(([rs])\)-(?:1-phenylethylamine|1-phenylethan-1-amine|α-methylbenzylamine)", label)
    if match:
        for tag in ("@", "@@"):
            amine = Chem.MolFromSmiles(f"N[C{tag}H](C)c1ccccc1")
            if Chem.FindMolChiralCenters(amine) == [(1, match[1].upper())]:
                return Chem.MolToSmiles(amine)


def _partner(key, second):
    if not isinstance(second, str):
        return second
    label = _text(second)
    if _text(key) in {_text(_LDA), "nah then alkyl halide", "nanh2 then alkyl halide"}:
        return _ALKYL_HALIDES.get(label, second)
    if _text(key) in {_PAIR, "alkoxide/ots"} and label in _ORGANIC_SALTS:
        return _ORGANIC_SALTS[label]
    if label in _DONORS:
        kind, structure = _DONORS[label]
        if kind == "Gilman" and _text(key) in {"gilman then h3o+", "r2culi then h3o+"}:
            return structure
        if kind != key and not (kind == "Grignard" and _text(key) in {
                "1 equiv grignard", "1 equivalent grignard", "grignard (1 equiv, acid quench)",
                "rmgx then aqueous workup (epoxide)"}):
            raise ValueError("Conflicting reagent and second partner.")
        return structure
    if key in {"primary amine/H+", "secondary amine/H+", "alkylamine/SNAr", "aza-Michael", "amine, heat (lactone)"}:
        return _amine_name(label) or second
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


def _solvent_alias(value):
    return _SOLVENTS.get(_text(value), value) if isinstance(value, str) else value


def _reaction_solvent(supplied, stated):
    """Reconcile two descriptions of the same stage, never the later quench."""
    supplied, stated = _solvent_alias(supplied), _solvent_alias(stated)
    if supplied and stated and _text(supplied) != _text(stated):
        raise ValueError("Conflicting solvent labels.")
    return stated or supplied


def _donor_label(label):
    workup = r"(?:h3o\+|h2o|aqueous workup)"
    match = re.fullmatch(rf"1\)\s*(.+?),?\s+2\)\s*{workup}", label)
    if not match:
        match = re.fullmatch(rf"(.+?)(?: then |/){workup}", label)
    return _DONORS.get(match[1] if match else label)


def _alkenal(label):
    """Straight-chain 2-enals, with no inferred double-bond geometry."""
    if label in {"acrolein", "propenal", "prop-2-enal"}:
        return "C=CC=O"
    match = re.fullmatch(r"(?:(?:\(([ez])\)|(?:\(2([ez])\))|(cis|trans))-\s*)?"
                         r"(but|pent|hex|hept|oct|non|dec)-2-enal", label)
    if not match:
        return None
    geometry = match[1] or match[2] or match[3]
    tail = "C" * (1 + ("but", "pent", "hex", "hept", "oct", "non", "dec").index(match[4]))
    if not geometry:
        return tail + "C=CC=O"
    return tail + "/C=C" + ("/" if geometry in {"e", "trans"} else "\\") + "C=O"


_CUPRATE = Chem.MolFromSmarts("[#6][Cu-][#6]")


def _named_first(reagent, substrate):
    """Identify a named input 1 when the user's drawing is input 2."""
    from . import _carbon_transfer, _carbonyl_donors, _ylide_transfer
    from ._carbonyl_names import _aldehyde
    from .core import molecule

    if not isinstance(reagent, str):
        return None
    match = re.fullmatch(r"(1,3-butadiene|buta-1,3-diene|isoprene|2-methyl-1,3-butadiene)"
                         r"(?:\s*[,/]\s*(?:heat|δ|thermal))?", _text(reagent))
    if match:
        diene = "C=C(C)C=C" if match[1] in {"isoprene", "2-methyl-1,3-butadiene"} else "C=CC=C"
        return "Diels-Alder", diene, ""
    stages = _stages(_ordered(_text(reagent)))
    if len(stages) == 1 and "dcc" in stages[0]:
        from ._condensation_partners import _coupling, _ESTERS
        if coupling := _coupling(stages[0], _ESTERS):
            return coupling
    if len(stages) == 1 and len(stages[0]) == 1:
        label = stages[0][0]
        if aldehyde := _aldehyde(label):
            donor = molecule(substrate)
            if donor.HasSubstructMatch(_ylide_transfer._YLIDE):
                return _ylide_transfer._KEY, aldehyde, ""
            if donor.HasSubstructMatch(_carbonyl_donors._MALONATE):
                return _carbonyl_donors._ENOLATE, aldehyde, ""
        elif label.endswith(("ane", "ene")) and (halide := _carbon_transfer._electrophile(label)):
            if molecule(substrate).HasSubstructMatch(_CUPRATE):
                return _carbon_transfer._KEY, halide, ""
    if transfer := _transfer_stage(stages):
        label, solvent = transfer
        if carbonyl := _carbonyl(label):
            donor = molecule(substrate)
            if len(Chem.GetMolFrags(donor)) != 1:
                return None
            matches = [key for key, site in (
                (_carbonyl_donors._ACETYLIDE, _carbonyl_donors._CC),
                ("Grignard", _GRIGNARD), ("RLi", _ORGANOLITHIUM),
            ) for _ in donor.GetSubstructMatches(site)]
            if len(matches) == 1:
                return matches[0], carbonyl, solvent
        if electrophile := _carbon_transfer._electrophile(label):
            return _carbon_transfer._KEY, electrophile, solvent
    if len(stages) == 2 and stages[1] in {("h3o+",), ("h2o", "h3o+"), ("h+", "h2o")}:
        enones = {("methyl vinyl ketone",): "CC(=O)C=C", ("mvk",): "CC(=O)C=C",
                  ("but-3-en-2-one",): "CC(=O)C=C", ("ethyl vinyl ketone",): "CCC(=O)C=C",
                  ("cyclohex-2-en-1-one",): "O=C1C=CCCC1"}
        if stages[0] in enones and molecule(substrate).HasSubstructMatch(_CUPRATE):
            return "Gilman then H3O+", enones[stages[0]], ""
    return None


def _conditions(label, raw, stages, substrate, second, notes):
    """Resolve simultaneous pairs separately from ordered or structure-dependent instructions."""
    from .core import molecule

    tokens = stages[0] if len(stages) == 1 else ()
    pair = set(tokens) if len(tokens) == 2 else set()
    if tokens in {("h+",), ("h3o+",)} and substrate is not None and second is None:
        from . import _carbonyl_tautomer as tautomer
        if tautomer._site(molecule(substrate), tautomer._ENOL):
            return tautomer._ENOL, None
    if len(stages) == 3:
        from . import _ylide_transfer
        if aldehyde := _ylide_transfer._ordered_partner(stages):
            return _ylide_transfer._STAGED, aldehyde
    if len(stages) == 2 and substrate is not None:
        from . import _diester_closure
        if closure := _diester_closure._resolve(molecule(substrate), stages):
            return closure, None
    if tokens and all(tokens) and substrate is not None:
        if (len(tokens) == 2 and "heat" in tokens) or (len(tokens) == 1 and tokens[0].endswith(" heat")):
            from . import _acyl_exchange
            amine = _amine_name(" ".join(t for t in tokens if t != "heat").removesuffix(" heat"))
            if amine and molecule(substrate).HasSubstructMatch(_acyl_exchange._LACTONE):
                return _acyl_exchange._OPEN, amine
        if len(tokens) == 1 and "phosphoran" in tokens[0]:
            from . import _ylide_transfer
            if ylide := _ylide_transfer._named(tokens[0]):
                return _ylide_transfer._KEY, ylide
        if "cui" in tokens:
            from . import _carbon_transfer
            if preparation := _carbon_transfer._preparation(molecule(substrate), tokens):
                return preparation, None
        catalyst = r"(?:catalytic acid|(?:h2so4|h\+|sulfuric acid) \(cat(?:alytic)?\.?\))"
        alcohol = re.fullmatch(rf"(\S+) {catalyst}|{catalyst} (\S+)", " ".join(tokens))
        if alcohol and (name := alcohol[1] or alcohol[2]) in _PRIMARY_ALCOHOLS:
            from ._acyl_exchange import _PRIMARY
            return _PRIMARY, _PRIMARY_ALCOHOLS[name]
        parts = " ".join(tokens).replace("nh2-nh2", "nh2nh2").split()
        if (len(parts) in (2, 3) and len(set(parts)) == len(parts)
                and set(parts) & {"nh2nh2", "hydrazine"}
                and set(parts) & {"koh", "naoh", "ho-", "oh-", "[oh-]"}
                and (len(parts) == 2 or "heat" in parts)
                and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[#6][CX3;!$(C(=O)[!#6;!#1])]=O"))):
            if "heat" not in parts:
                notes.append("Hydrazine and hydroxide: assume heating for Wolff-Kishner reduction. "
                             "Without heating the reaction may stop at the hydrazone.")
            return "NH2NH2/KOH/heat", None
        buffered = re.fullmatch(r"(.+?)\s+ph\s*=?\s*(?:4|5)(?:\.0+)?", " ".join(tokens))
        if buffered and (amine := _AMINES.get(buffered[1])) and amine.endswith("N"):
            notes.append("Mildly acidic buffer: assume enough free primary amine and water removal "
                         "for condensation. The pH alone does not establish conversion.")
            return "primary amine/H+", amine
    if len(tokens) == 1 and substrate is not None and re.fullmatch(
            r"(?:one|1(?:\.0+)?)\s*eq(?:uiv(?:alent)?)?\.? (?:of )?(?:lda|lithium diisopropylamide)", tokens[0]):
        from . import _ester_enolate
        if _ester_enolate._site(molecule(substrate)):
            return _ester_enolate._KEY, None
    if tokens and all(tokens) and substrate is not None:
        from . import _ketal_cleavage
        if _ketal_cleavage._site(molecule(substrate)):
            water = r"(?:excess (?:water|h2o)|(?:water|h2o) \(excess\))"
            acid = r"(?:catalytic acid|(?:h2so4|h\+|sulfuric acid) \(cat(?:alytic)?\.?\))"
            if re.fullmatch(rf"{water} {acid}|{acid} {water}", " ".join(tokens)):
                return _ketal_cleavage._KEY, None
    if tokens and all(tokens) and substrate is not None and label.count("strong acid") <= 1:
        from ._acyl_exchange import _HOT
        components = re.sub(r"\bstrong acid\b", "", " ".join(tokens)).split()
        if (sorted(components) in (["h2o", "hcl", "heat"], ["h2o", "hcl", "reflux"])
                and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[NH2]"))):
            return _HOT, None
    if len(stages) == 2 and stages[0] in {("mcpba",), ("m-cpba",)} and substrate is not None:
        from . import _epoxy_sequence
        if profile := _epoxy_sequence._resolve(molecule(substrate), stages):
            return profile, None
    if tokens == ("h2so4",) and substrate is not None:
        from . import _dehydration_sites
        if profile := _dehydration_sites._resolve(molecule(substrate), stages):
            return profile, None
    if pair == {"dmso", "heat"} and substrate is not None:
        from . import _tertiary_capture
        if _tertiary_capture._benzylic(molecule(substrate), _tertiary_capture._HOT):
            return _tertiary_capture._HOT, None
    if extent := _amount(label):
        notes.append(f"Explicit amount: {label}. Using the {extent} addition model.")
        return extent, None
    alkyl = re.fullmatch(r"(nah|sodium hydride|nanh2|sodium amide) then (.+)", label)
    if alkyl and alkyl[2] in _ALKYL_HALIDES:
        from ._williamson import _KEY
        key = "NaNH2 then alkyl halide" if alkyl[1] in {"nanh2", "sodium amide"} else _KEY
        return key, _ALKYL_HALIDES[alkyl[2]]
    if tokens in _BARE_SURFACES:
        metal = "Pt" if "pt" in pair else "Pd"
        notes.append(f"Assuming the supported {metal}/C surface model; catalyst support unspecified.")
        return _BARE_SURFACES[tokens], None
    ylide = re.fullmatch(r"ph3p(?:=ch|\+-?ch\(-\))(2|me|ch3|et|ch2ch3|ph)", label)
    if ylide:
        tail = {"2": "[CH2-]", "me": "C[CH-]", "ch3": "C[CH-]", "et": "CC[CH-]",
                "ch2ch3": "CC[CH-]", "ph": "c1ccccc1[CH-]"}[ylide[1]]
        return "Wittig", tail + "[P+](c1ccccc1)(c1ccccc1)c1ccccc1"
    if substrate is None:
        return None
    if pair == {"nbs", "heat"}:
        notes.append("Heat is assumed to initiate the NBS radical chain.")
        return "NBS/hv", None
    if (len(stages) == 2 and stages[0] in {("h+", "hno3"), ("h2so4", "hno3")}
            and stages[1] in {("naome",), ("sodium methoxide",), ("ch3ona",)}):
        return "HNO3/H+ then NaOMe", None
    if (len(stages) == 3 and stages[0] in {("ch3i",), ("mei",), ("methyl iodide",), ("excess mei",)}
            and stages[1] in {("ag2o",), ("ag2o", "h2o")} and stages[2] == ("heat",)):
        from ._nitrogen_stages import _HOFMANN, _prepare
        if _prepare(molecule(substrate), _HOFMANN):
            notes.append("A tertiary amine needs only one methylation. Assume wet silver oxide "
                         "for hydroxide exchange before heating.")
            return _HOFMANN, None
    if label == "maleic anhydride":
        return "Diels-Alder", "O=C1OC(=O)C=C1"
    if (second is not None and pair & {"l2pd", "pdl2", "pd", "pd(pph3)4"}
            and pair & {"et3n", "net3", "triethylamine", "(ch3ch2)3n", "(c2h5)3n"}):
        from . import _heck
        if _heck._site(molecule(substrate), molecule(second)):
            return _heck._KEY, None
    if tokens in {("nah",), ("sodium hydride",)}:
        from ._ionic_carbon import _SALT, _YLIDE
        if molecule(substrate).HasSubstructMatch(_SALT):
            return _YLIDE, None
    if pair in ({"nanh2", "nh3"}, {"nanh2", "nh3(l)"}):
        notes.append("Assume the stated ammonia is the liquid reaction solvent.")
        if not molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("c-[F,Cl,Br,I]")):
            return "NaNH2", None
        from ._aryne import _KEY
        return _KEY, None
    if tokens in {("buli",), ("nbuli",), ("n-buli",), ("n-butyllithium",)}:
        from ._internal_capture import _AMINE, _HALIDE, _NH
        m = molecule(substrate)
        if m.HasSubstructMatch(_NH) and m.HasSubstructMatch(_HALIDE):
            notes.append("Assuming n-butyllithium as base, not a carbon donor.")
            return _AMINE, None
    if tokens in {("h+",), ("catalytic acid",)}:
        from . import _alcohol_shift
        from . import _imine_ring
        from ._internal_capture import _EPOXIDE, _ETHER, _OH
        m = molecule(substrate)
        if (tokens == ("catalytic acid",) and re.search(r"\b(?:h2so4|sulph?uric acid|sulfuric acid)\b", label)
                and not m.GetRingInfo().NumRings() and _alcohol_shift._site(m)):
            return _alcohol_shift._CAT, None
        if tokens == ("catalytic acid",) and _imine_ring._site(m):
            return _imine_ring._KEY, None
        if (tokens == ("catalytic acid",) and not m.GetRingInfo().NumRings()
                and m.HasSubstructMatch(Chem.MolFromSmarts("[CH](=O)[CX4][CX4][CX4][OH,$([CX4][OH])]"))):
            notes.append("Using the catalytic-acid hemiacetal model; no tosyl group is transferred.")
            return "TsOH (cat)", None
        if m.HasSubstructMatch(_EPOXIDE) and m.HasSubstructMatch(_OH):
            return _ETHER, None
    if label in {"-oh", "oh-", "ho-", "[oh-]"} and substrate is not None:
        from ._ionic_event import _HYDROXIDE, _site
        if _site(molecule(substrate), _HYDROXIDE):
            return _HYDROXIDE, None
    if tokens in {("oh-",), ("naoh",), ("koh",)}:
        from ._proton_sites import _OH, _PHENOL
        if molecule(substrate).HasSubstructMatch(_OH):
            return _PHENOL, None
    if tokens == ("h2o",) or pair == {"h2o", "heat"}:
        from ._condition_products import _DIAZO, _DIAZONIUM
        if molecule(substrate).HasSubstructMatch(_DIAZONIUM):
            notes.append("Aryl diazonium in water: assuming warming for nitrogen loss.")
            return _DIAZO, None
        if "heat" in pair:
            return "H2O/heat", None
    if (len(stages) == 2 and stages[0] == ("sia2bh",)
            and stages[1] in {("h2o2", "oh-"), ("h2o2", "naoh"), ("h2o2", "koh")}
            and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))):
        notes.append("Bulky borane followed by alkaline peroxide: using the terminal-alkyne "
                     "hydration model, not a prediction of reagent-specific selectivity.")
        return "9-BBN/H2O2", None
    if tokens == ("catalytic acid",) and molecule(substrate).HasSubstructMatch(
            Chem.MolFromSmarts("[OH]-[CX4]")) and molecule(substrate).HasSubstructMatch(
                Chem.MolFromSmarts("C(=O)[OH]")):
        notes.append("Hydroxy acid: testing intramolecular esterification under catalytic acid.")
        return "H+ (cat)", None
    if ((pair in ({"strong acid", "heat"}, {"h3o+", "heat"})
         or re.fullmatch(r"h3o\+ (?:\(strong acid (?:and )?heat\)|strong acid (?:and )?heat)", " ".join(tokens)))
            and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("C(=O)[CX4]C(=O)O[#6]"))):
        return "H3O+, heat (beta-keto ester)", None
    if (substrate is not None and (pair in ({"h3o+", "heat"}, {"h3o+", "reflux"})
            or (len(tokens) == 3 and "h2o" in tokens and set(tokens) & {"heat", "reflux"}
                and set(tokens) & {"h+", "h2so4", "catalytic acid", "h3o+"}))
            and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)!@O[CX4;!H0]"))):
        notes.append("Heated aqueous acid: test reversible ester hydrolysis with excess water.")
        return "H2O/H+", None
    if pair in ({"catalytic acid", "h2o"}, {"h+", "h2o"}):
        return "H2O/H+", None
    if (len(stages) == 2 and stages[0] == ("oso4",)
            and stages[1] in {("h+",), ("h3o+",), ("dilute h+",), ("dilute h3o+",),
                              ("aqueous workup",), ("h2o",), ("h+", "h2o")}):
        notes.append("Assume aqueous cleavage of the cyclic osmate ester after syn addition. "
                     "No subsequent oxidative cleavage is specified.")
        return ("OsO4" if stages[1] in {("aqueous workup",), ("h2o",)} else "OsO4 then H+"), None
    if tokens in {("h2so4",), ("h+",), ("h3o+",)}:
        from ._diol_migration import _DIOL, _KEY
        if molecule(substrate).HasSubstructMatch(_DIOL):
            notes.append("Vicinal diol: considering acid-catalyzed migration; elimination can compete.")
            return _KEY, None
        from ._ring_conditions import _DIENE, _DIENONE
        if molecule(substrate).HasSubstructMatch(_DIENE):
            return _DIENONE, None
    if pair == {"br2", "heat"}:
        from ._alkene_workups import _hydrocarbon
        from ._ring_conditions import _BROMINE, _RING
        graph = molecule(substrate)
        if graph.HasSubstructMatch(_RING):
            return _BROMINE, None
        if _hydrocarbon(graph) and all(b.GetBondType() == Chem.BondType.SINGLE for b in graph.GetBonds()):
            notes.append("Heat rather than light initiates Br–Br homolysis. Use the same radical "
                         "propagation steps, assuming monobromination; further substitution can occur.")
            return "Br2/hv", None
    if stages in {(("h2o2",), ("heat",)), (("h2o2",), ("heat",), ("workup",))}:
        from ._cope_elimination import _KEY
        if molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[N;X3;H0;+0]")):
            return _KEY, None
    if len(stages) == 1 or stages[1:] in {(("workup",),), (("aqueous workup",),)}:
        from ._condition_products import _IMIDE
        if stages[0] == ("nh2nh2",) and molecule(substrate).HasSubstructMatch(
                Chem.MolFromSmarts("C(=O)N([CX4])C(=O)")):
            notes.append("Hydrazinolysis: neutral products assume isolation after workup.")
            return _IMIDE, None
        if len(stages[0]) == 3 and "h2o" in stages[0] and set(stages[0]) & {"naoh", "koh", "oh-"}:
            for halogen in ("Br2", "Cl2"):
                if halogen.lower() in stages[0] and molecule(substrate).HasSubstructMatch(
                        Chem.MolFromSmarts("[#6]C(=O)[NH2]")):
                    notes.append("Aqueous hypohalite and primary amide: testing Hofmann rearrangement. "
                                 "The hydroxide counterion is omitted.")
                    return halogen + "/NaOH/H2O", None
    heat = {"heat", "δ", "thermal"}
    if (second is None and substrate is not None and len(tokens) == 3 and "h2o" in tokens
            and set(tokens) & {"naoh", "koh", "oh-"}
            and set(tokens) & {"heat", "reflux", "heat (forcing conditions)"}
            and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[#6]C#N"))):
        from ._condition_products import _NITRILE
        return _NITRILE, None
    if (second is None and len(stages) == 1 and tokens in {
            ("heat", "naoh"), ("h2o", "heat", "naoh"), ("heat", "koh"), ("h2o", "heat", "koh")}):
        from ._self_aldol import _DRY, _site
        if _site(molecule(substrate)):
            notes.append("Heated hydroxide: testing self-aldol condensation in aqueous base.")
            return _DRY, None
    heated_base = (len(stages) == 2 and stages[1] == ("heat",)
                   and stages[0] in {("h2o", "naoh"), ("h2o", "koh"), ("h2o", "oh-")})
    if (heated_base or label in {"base", "a base", "aqueous base", "basic aqueous solution"}) and second is None:
        from ._cyclic_aldol import _sites
        m = molecule(substrate)
        if (len(m.GetSubstructMatches(Chem.MolFromSmarts("C=O"))) == 2
                and any(size in (5, 6) for _, size, _ in _sites(m))):
            if heated_base:
                notes.append("Aqueous base followed by heating: testing conjugative aldol dehydration.")
                return "intramolecular aldol condensation", None
            notes.append("Two carbonyls can close a five- or six-membered ring. Testing aqueous "
                         "intramolecular aldol addition and possible dehydration; base alone "
                         "does not specify the endpoint.")
            return "intramolecular aldol", None
    if second is None and (tokens in {("hv",), ("photochemical",)} or (
            pair & {"hv", "photochemical"} and pair & {
                "dis", "disrotation", "disrotatory", "con", "conrotation", "conrotatory"})):
        m = molecule(substrate)
        size = 2 * len(m.GetSubstructMatches(Chem.MolFromSmarts("C=C")))
        expected = "dis" if size == 4 else "con"
        if (size in (4, 6) and (not pair or any(word.startswith(expected) for word in pair))
                and (m.HasSubstructMatch(Chem.MolFromSmarts("-".join(["[CX3;!R]=[CX3;!R]"] * (size // 2))))
                     or (size == 4 and m.HasSubstructMatch(Chem.MolFromSmarts(
                         "[CX3;!R]=[CX3;R1;r5,r6,r7]-@[CX3;R1;r5,r6,r7]=[CX3;!R]"))))):
            notes.append(f"Testing {expected}rotatory photochemical closure in both senses. "
                         "Photoisomerization and other competing paths are not ranked.")
            return f"photochemical {size}pi closure", None
    if pair == {"hcl", "heat"}:
        from ._alcohol_shift import _site
        if _site(molecule(substrate)):
            notes.append("Heating can promote elimination. Compare direct and shifted products; "
                         "temperature and product distribution are unspecified.")
            return "HCl", None
    if (pair & heat and pair & {"ho-", "oh-", "hydroxide", "hydroxide ion", "naoh", "koh"}
            and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[N+;X4;H0]([C])([C])([C])[C]"))):
        from ._onium_elimination import _KEY
        notes.append("Heated hydroxide with a preformed quaternary ammonium ion: testing Hofmann E2.")
        return _KEY, None
    if (label in {"h2cro4", "chromic acid", "excess chromic acid", "excess h2cro4"}
            or (pair & heat and pair & {"h2cro4", "chromic acid"})):
        from ._chromic_oxidation import _KEY
        m = molecule(substrate)
        if (not pair and not label.startswith("excess ") and
                len(m.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))) == 1):
            return "Jones", None
        notes.append("Assuming sufficient chromic acid for complete oxidation; "
                     "alkylbenzene side-chain oxidation requires forcing conditions.")
        return _KEY, None
    partner_label = next(iter(pair - heat)) if pair & heat and len(pair - heat) == 1 else label
    from ._ion_pairs import _DIENE
    diene = molecule(substrate).HasSubstructMatch(_DIENE)
    if diene and pair & heat:
        if partner_label == "maleic anhydride":
            return "Diels-Alder", "O=C1OC(=O)C=C1"
        ester = re.fullmatch(r"(?:1 (?:eq\.?|equiv\.?|equivalent) |one equivalent )?"
                             r"di(methyl|ethyl) (?:acetylenedicarboxylate|but-2-ynedioate)", partner_label)
        if ester or partner_label == "dmad":
            alkyl = "CC" if ester and ester[1] == "ethyl" else "C"
            return "Diels-Alder", alkyl + "OC(=O)C#CC(=O)O" + alkyl
    alkyne = re.fullmatch(r"(?:(\d+)-)?([a-z]+)(?:-(\d+)-)?yne", partner_label)
    if diene and alkyne and alkyne[2] in _STEMS and not (alkyne[1] and alkyne[3]):
        size = _STEMS.index(alkyne[2]) + 1
        locant = int(alkyne[1] or alkyne[3] or (1 if size <= 3 else 0))
        if 0 < locant <= size // 2:
            return "Diels-Alder", "C" * locant + "#" + "C" * (size - locant)
    if diene and pair & heat and partner_label in _FLUOROALKENE:
        notes.append("Thermal diene capture: CF3 withdraws inductively. This alone does not "
                     "establish which orientation or approach dominates.")
        return "Diels-Alder", "C=CC(F)(F)F"
    if diene and (enal := _alkenal(partner_label)):
        notes.append("Conjugated diene and an unsaturated aldehyde: testing a thermal [4+2] "
                     "cycloaddition. Other reaction classes and relative rates are unresolved.")
        return "Diels-Alder", enal
    from . import _nitrone
    if _nitrone._matches(molecule(substrate)):
        if label in heat and second is not None:
            return _nitrone._KEY, None
        if alkene := _nitrone._named(label):
            return _nitrone._KEY, alkene
    if label in heat and second is not None:
        from . import _dipolar_capture
        if next(_dipolar_capture._sites(molecule(substrate), molecule(second)), None):
            return _dipolar_capture._KEY, None
        acceptor = Chem.MolFromSmarts("C=,#C-[$([C,S,N]=O),$(C#N)]")
        if diene and molecule(second).HasSubstructMatch(acceptor):
            notes.append("Heat with a conjugated diene and activated dienophile: testing [4+2] "
                         "cycloaddition. Heat alone does not establish a unique pathway.")
            return "Diels-Alder", None
    if pair == {"h2so4", "h2o"} and molecule(substrate).HasSubstructMatch(
            Chem.MolFromSmarts("[#6]C(=[N][OH])[#6]")):
        notes.append("Ketoxime: assuming sufficiently strong acid for Beckmann rearrangement; "
                     "hydrolysis can compete in water.")
        return "Beckmann", None
    if label in _AMINES or ("N" in raw and " " not in raw and _identity(raw)):
        amine = _AMINES.get(label, raw)
        if (molecule(amine).HasSubstructMatch(Chem.MolFromSmarts("[NX3;H1,H2;+0]-[CX4]"))
                and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts(
                    "[F,Cl,Br]-[$(c1ccc([N+](=O)[O-])cc1),$(c1ccccc1[N+](=O)[O-])]"))):
            notes.append("Nitro activation ortho or para to aryl halide: assuming excess amine for SNAr.")
            return "alkylamine/SNAr", amine
    return None


def _single_event_dose(label, substrate):
    """Read equivalent notation only for a supported single-event model."""
    token = re.split(r"[,/]| in ", label, maxsplit=1)[0]
    dose = _equivalents(token)
    if not dose:
        return None
    name, quantity = dose
    rest = label[len(token):]
    if not 1 <= float(quantity) <= 2:
        return None
    if name in {"hydrogen", "h2"} and float(quantity) == 1 and "lindlar" in rest:
        return name, quantity, rest
    if name in {"methylenetriphenylphosphorane", "ph3p=ch2"} and float(quantity) < 2:
        return name, quantity, rest
    if _SALTS.get(name) not in {"NaN3", "NaCN", "NaSMe", "NaSPh"}:
        return None
    if float(quantity) >= 2:
        if substrate is None:
            return None
        from .core import molecule
        from ._reactivity import _features
        features = _features(molecule(substrate))
        if len(features.get("alkyl electrophile", ())) != 1 or features.keys() & {
                "strained epoxide", "sulfonate", "aldehyde", "ketone", "acid halide", "conjugated acceptor"}:
            return None
    return name, quantity, rest


def _carbonyl_dose(stages, substrate, notes):
    """Allow one addition only at an isolated aldehyde or ketone, before workup."""
    if substrate is None or len(stages) > 2:
        return stages
    doses = [(token, dose) for token in stages[0] if (dose := _equivalents(token))]
    if len(doses) != 1:
        return stages
    token, (name, quantity) = doses[0]
    donor = _component(name)
    if not 1 <= float(quantity) < 2:
        return stages
    normalized = (tuple(sorted(donor if x == token else x for x in stages[0])), *stages[1:])
    borohydride = donor == "nabh4"
    if not borohydride:
        if _DONORS.get(donor, (None,))[0] != "Grignard" or not _transfer_stage(normalized):
            return stages
    from .core import molecule
    from ._reactivity import _acidic, _features, _multiple_acceptors
    features = _features(molecule(substrate))
    if sum(len(features.get(k, ())) for k in ("aldehyde", "ketone")) != 1:
        return stages
    if features.keys() & {"acid halide", "acid", "conjugated acceptor", "strained epoxide"}:
        return stages
    if not borohydride and (_multiple_acceptors([features]) or features.keys() & _acidic):
        return stages
    notes.append(f"Explicit dose: {quantity} equiv of {name}. Model one carbonyl addition; "
                 "the dose does not establish conversion.")
    return normalized


def _interpret(reagent, second, solvent, substrate=None):
    """Resolve explicit labels only; leave unknown labels for strict profile lookup."""
    if not isinstance(reagent, str):
        return reagent, second, solvent, []
    label = _text(reagent)
    notes = []
    # Preserve amounts in the printed context. Only resolve them where
    # they support one event and cannot silently authorize another stage.
    dose = _single_event_dose(label, substrate)
    if dose:
        name, quantity, rest = dose
        notes.append(f"Explicit {quantity} equivalents of {name}; model one reaction event.")
        label = name + rest
    if label == "methylenetriphenylphosphorane":
        label = "ph3p=ch2"
    pressure = re.fullmatch(r"(h2|hydrogen) \(1(?:\.0+)? atm\)([ ,/+].+)", label)
    if pressure:
        notes.append("Hydrogen at one atmosphere specifies pressure, not equivalents.")
        label = pressure[1] + pressure[2]
    solvent = _solvent_alias(solvent)
    # A simultaneous salt/medium pair can be printed in either order.
    # Keep "in" directional and never reorder components across stages.
    reverse = re.fullmatch(r"([^/,]+?)\s*[,/]\s*([^/,]+)", label)
    if (reverse and reverse[1] in {*_SOLVENTS, "dmf", "dmso", "meoh", "etoh", "water", "thf", "ether"}
            and _ion_pair(reverse[2]) in _SALTS):
        label = f"{reverse[2]}, {reverse[1]}"
    embedded = re.fullmatch(r"(.+?) in (.+)", label)
    if not embedded:
        compact = re.fullmatch(r"([^/,]+)[/,]\s*(.+)", label)
        if compact and (_ion_pair(compact[1].strip()) in _SALTS or compact[1] in _ORGANIC_SALTS
                        or compact[1].removeprefix("excess ") in _AMINES
                        or compact[1] in {"buli", "nbuli", "n-buli", "n-butyllithium"}):
            embedded = compact
    if embedded and " then " not in _ordered(embedded[1]) and embedded[2] in {*_SOLVENTS, "thf", "dry thf", "dcm", "dmf", "dmso",
                                    "ether", "dry ether", "meoh", "etoh", "water", "pyridine"}:
        label, stated = (s.strip() for s in embedded.groups())
        solvent = _reaction_solvent(solvent, stated)
        notes.append(f"Explicit reaction medium: {solvent}.")
    label = _ion_pair(_ordered(label))
    stages = _stages(label)
    if stages in {(("nanh2", "nh3"),), (("nanh2", "nh3(l)"),),
                  (("na", "nh3"),), (("2 na", "nh3"),)}:
        if ("nanh2" not in stages[0] and _text(solvent) in {"methanol", "meoh", "ethanol", "etoh",
                                                            "tert-butanol", "tbuoh"}):
            notes.append("Liquid ammonia is the reduction medium. Treat the alcohol as a proton donor.")
        elif solvent and _text(solvent) not in {"nh3", "nh3(l)", "liquid ammonia", "ammonia", "liquid nh3"}:
            raise ValueError("Conflicting solvent labels.")
        else:
            solvent = "NH3"
    if (substrate is not None and stages == (("nanh2",),)
            and _text(solvent) in {"nh3", "nh3(l)", "liquid ammonia", "ammonia", "liquid nh3"}):
        stages = (("nanh2", "nh3"),)
    stages = _carbonyl_dose(stages, substrate, notes)
    staged = _transfer_stage(stages)
    if staged and staged[0] in _DONORS:
        name, stated = staged
        solvent = _reaction_solvent(solvent, stated)
        label = name + " then h3o+"
        notes.append("Organometallic addition precedes the stated workup. Neutral product assumed.")
    match = _match(stages)
    if (len(stages) == 1 and len(stages[0]) in {2, 3} and "excess water" in stages[0]
            and set(stages[0]) & {"dilute aqueous hcl", "h3o+", "dilute h3o+"}
            and (len(stages[0]) == 2 or set(stages[0]) & {"heat", "warm", "reflux"})
            and substrate is not None):
        from .core import molecule
        if molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[OX2;H0][CX4][OX2;H0]")):
            match = "H2O/H+", "water"
            notes.append("Dilute acid and excess water favor acetal cleavage. No conversion or rate inferred.")
    if stages == (("meoh", "naome"), ("h2o",)) and substrate is not None:
        from .core import molecule
        if molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CH2]1[CX4]O1")):
            match = "NaOMe", "MeOH"
            notes.append("Water is a separate protonation workup after methoxide opening in methanol.")
    if match == ("NaI/acetone", "acetone") and substrate is not None:
        from .core import molecule
        if molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CX4]-Cl")):
            match = "NaI", "acetone"
            notes.append("Assume dry acetone. Precipitation of NaCl can drive iodide exchange.")
    if match and stages[-1] == ("h2o", "zn") and match[0] == "O3/Me2S":
        notes.append("Zn/water is the reductive workup. The O3/Me2S profile models the same "
                     "carbonyl endpoints only; zinc byproducts are not modeled.")
    if match and match[0] == "NaOH/H2O then H3O+":
        notes.append("Heat the aqueous hydroxide first. Acid is a separate workup; Na⁺ or K⁺ is a spectator.")
        if "cold" in stages[-1]:
            notes.append("Cooling applies to the acid workup only.")
    if staged and staged[0] == "excess lialh4" and stages[1] in {
            ("workup",), ("aqueous workup",), ("h2o",), ("h3o+",), ("mild acid",)}:
        from . import _exhaustive_hydride as lah
        from .core import molecule
        multiple = substrate is not None and len(lah._sites(molecule(substrate))) > 1
        match = (lah._KEY if multiple else "LiAlH4"), staged[1]
        notes.append("Excess LiAlH4 precedes the aqueous workup. Check all reducible sites.")
    if match and set(stages[0]) & {"heat", "reflux"} and match[0] in {"NaOMe", "NaOEt", "KOtBu", "NaOH"}:
        notes.append("Heating is specified. Compare substitution with elimination; no numerical temperature inferred.")
        if match[0] == "NaOH":
            notes.append("Alcoholic hydroxide can equilibrate with alkoxide. Using the small-base model; "
                         "counterion and alkoxide fraction unresolved.")
    if match and match[0] == "ICH2ZnI/ether" and "ch2i2" in stages[0]:
        notes.append("Zn–Cu and diiodomethane generate ICH2ZnI. Assume dry ether; "
                     "the replay starts at methylene transfer.")
    if match and stages[-1] in {("reductive workup",), ("oxidative workup",)} and match[0].startswith("O3/"):
        notes.append(f"Using {match[0]} as a model for the stated {stages[-1][0]}; "
                     "the workup reagent was not specified.")
    from . import (
        _anion_closure,
        _carbonyl_roles,
        _ketal_workup,
        _organometal_stages,
        _thermal_roles,
    )
    from ._condensation_partners import _named
    from .core import molecule
    named = _named(stages[0]) if len(stages) == 1 else _organometal_stages._named(stages, _DONORS, substrate)
    if substrate is not None and not named and not match:
        from . import _diene_exchange
        if len(stages) == 2 and (exchange := _diene_exchange._resolve(molecule(substrate), stages)):
            match = exchange, "MeOH"
        elif stages == (("heat",),) and second is None:
            from . import _acid_endpoints
            if thermal := (_thermal_roles._resolve(molecule(substrate), stages)
                           or _anion_closure._resolve(molecule(substrate), stages)):
                match = thermal, ""
            elif _acid_endpoints._site(molecule(substrate), _acid_endpoints._MALONIC):
                match = _acid_endpoints._MALONIC, ""
        elif len(stages) in (2, 3):
            from . import _enamine_acylation
            named = (_carbonyl_roles._resolve(molecule(substrate), stages, _DONORS)
                     or _ketal_workup._resolve(molecule(substrate), stages, _DONORS))
            if not named and (acyl := _enamine_acylation._resolve(stages)):
                stated = next((s for s in stages[0] if s.replace(" ", "") in _enamine_acylation._DRY), "")
                named = _enamine_acylation._KEY, acyl, stated
    if named:
        name, partner, stated = named
        if name == "Grignard":
            notes.append("Explicit two equivalents of RMgX: both additions precede aqueous workup. "
                         "Replay includes protonation of both alkoxides.")
        match = name, stated
    if substrate is not None and second is None:
        from ._base_equilibria import _resolve
        if equilibrium := _resolve(substrate, stages, _text(solvent)):
            match = equilibrium, solvent if _text(solvent) in {"h2o", "aqueous"} else "water"
    if match:
        profile, stated = match
        if profile == "BH3" and len(stages) == 2 and substrate is not None:
            from . import _alkyne_addition
            if _alkyne_addition._sites(molecule(substrate), _alkyne_addition._TERMINAL):
                profile = _alkyne_addition._TERMINAL
        if profile == "LiAlH4" and len(stages) == 2 and stages[1] in {
                ("h+",), ("dilute h+",), ("dilute h3o+",), ("mild acid",)}:
            notes.append("Acid is added after reduction. Neutral amines represent isolation "
                         "after basification; in acidic solution they are protonated.")
        if stated:
            solvent = _reaction_solvent(solvent, stated)
            notes.append(f"Explicit reaction medium: {stated}.")
        condition = profile, partner if named else None
    else:
        condition = _conditions(label, reagent, stages, substrate, second, notes)
    donor = _donor_label(label)
    enone = acrylate = False
    if substrate is not None and (label in _AMINES or (donor and donor[0] == "Gilman")):
        from ._enone_addition import _acceptor, _acrylate
        from .core import molecule
        acceptor = molecule(substrate)
        enone = _acceptor(acceptor) is not None
        acrylate = label in _AMINES and _acrylate(acceptor, molecule(_AMINES[label])) is not None
    implicit = None
    amount = re.fullmatch(r"1\s*equiv(?:alent)?\.?\s+(.+)", label)
    alkylation = re.fullmatch(r"lda then (.+) then (?:water|h2o|aqueous workup)", label)
    if condition:
        key, implicit = condition
    elif (stages in {(("excess nh3(aq)",),), (("excess aqueous ammonia",),)}
          and substrate is not None and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)Cl"))):
        key, implicit = "acyl chloride + nucleophile", "N"
        solvent = _reaction_solvent(solvent, "water")
        notes.append("Ammonia is in excess; its aqueous concentration is unspecified.")
    elif ((stages == (("excess nh3",),) or label.removeprefix("excess ") in _AMINES)
          and substrate is not None and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)Cl"))):
        key = "acyl chloride + nucleophile"
        implicit = "N" if stages == (("excess nh3",),) else _AMINES[label.removeprefix("excess ")]
    elif label in {"alh4-", "[alh4-]", "alh₄⁻", "alh4⁻", "tetrahydroaluminate"}:
        key = "tetrahydridoaluminate"
    elif label in {"hc≡c-", "h-c≡c-", "hc#c-", "h-c#c-", "acetylide ion", "ethynyl anion"}:
        key = "ethynyl anion"
    elif label in {"methoxide ion", "methoxide", "meo-", "ch3o-", "ethoxide ion",
                   "ethoxide", "eto-", "ch3ch2o-"}:
        key = "NaOMe" if label.startswith(("me", "ch3o")) else "NaOEt"
        notes.append(f"Free alkoxide: using the {key} model without a counterion preference.")
    elif label == "zn" and _text(solvent) in {"acoh", "hoac", "acetic acid", "ch3cooh"}:
        key = "Zn/AcOH"
    elif alkylation and alkylation[1] in _ALKYL_HALIDES:
        key, implicit = _LDA, _ALKYL_HALIDES[alkylation[1]]
    elif amount and _DONORS.get(amount[1], ("",))[0] == "Grignard":
        from ._excess import _QUENCH
        key, implicit = _QUENCH, _DONORS[amount[1]][1]
        notes.append("One equivalent: testing carboxylic acid neutralization before workup only.")
    elif (enone or acrylate) and label in _AMINES:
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
    if _text(key) in {"lindlar", "lindlar catalyst"} and substrate is not None:
        from ._condition_products import _REDUCE
        from .core import molecule
        if len(molecule(substrate).GetSubstructMatches(Chem.MolFromSmarts("C#C"))) > 1:
            key = canonical = _REDUCE
    resolved = _partner(canonical, second)
    if canonical == "Grignard" and substrate is not None:
        from .core import molecule
        if molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[CX4]1[CX4]O1")):
            from ._carbon_substitution import _EPOXIDE
            key = canonical = _EPOXIDE
    if implicit is not None:
        if resolved is not None and _identity(resolved) != _identity(implicit):
            raise ValueError("Conflicting second partner: reagent already specifies a structure.")
        resolved = implicit
    if implicit is not None or resolved is not second:
        detail = " Using the profile's workup model." if canonical in {"Grignard", "RLi"} else ""
        notes.append(f"Explicit partner for {canonical}: {resolved}.{detail}")
    return key, resolved, solvent, notes
