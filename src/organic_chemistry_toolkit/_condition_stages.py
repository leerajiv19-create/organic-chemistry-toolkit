"""Whole-stage matching: unordered components inside a stage, ordered stages across arrows."""

import re
from functools import lru_cache

from ._question_grammar import _REQUEST, _SUBJECT, _output_clause, _reagent_first

_WORDS = {
    "hydrogen": "h2", "bromine": "br2", "chlorine": "cl2",
    "ferric bromide": "febr3", "iron(iii) bromide": "febr3",
    "ferric chloride": "fecl3", "iron(iii) chloride": "fecl3",
    "sulfuric acid": "h2so4", "sulphuric acid": "h2so4", "nitric acid": "hno3",
    "excess hydrogen": "excess h2", "hydrogen (excess)": "excess h2", "h2 (excess)": "excess h2",
    "diiodomethane": "ch2i2", "zinc-copper couple": "zn-cu", "zn-cu couple": "zn-cu",
    "pd-c": "pd/c", "pt-c": "pt/c",
    "sodium hydroxide": "naoh", "potassium hydroxide": "koh", "ethyl acetate": "etoac",
    "hydroxide ion": "oh-", "ho-": "oh-", "hydroxide": "oh-",
    "water": "h2o", "methanol": "meoh", "ch3oh": "meoh",
    "ethanol": "etoh", "ch3ch2oh": "etoh", "c2h5oh": "etoh",
    "dichloromethane": "dcm", "ch2cl2": "dcm", "tetrahydrofuran": "thf",
    "diethyl ether": "ether", "et2o": "ether", "sodium borohydride": "nabh4",
    "lithium aluminum hydride": "lialh4", "lithium aluminium hydride": "lialh4",
    "lah": "lialh4", "ozone": "o3", "hydrogen peroxide": "h2o2",
    "9-borabicyclo[3.3.1]nonane": "9-bbn",
    "dimethyl sulfide": "me2s", "dms": "me2s", "(ch3)2s": "me2s",
    "hydrazine": "nh2nh2", "h2nnh2": "nh2nh2", "light": "hv", "hν": "hv",
    "δ": "heat", "thermal": "heat", "liquid nh3": "nh3",
    "aqueous work-up": "aqueous workup", "work-up": "workup",
    "appropriate work-up": "workup", "appropriate workup": "workup",
    "bh3·thf": "bh3-thf", "bh3.thf": "bh3-thf", "bh3•thf": "bh3-thf", "borane": "bh3",
    "sodium amide": "nanh2", "sodium methoxide": "naome", "sodium ethoxide": "naoet",
    "hydrochloric acid": "hcl", "hydrogen chloride": "hcl", "magnesium": "mg",
    "hydronium": "h3o+", "dibal": "dibal-h", "hydrogen bromide": "hbr",
    "mercuric acetate": "hg(oac)2", "mercury(ii) acetate": "hg(oac)2",
    "sodium nitrite": "nano2", "ethyl bromide": "etbr", "ch3ch2br": "etbr",
    "sulfur trioxide": "so3", "sodium carbonate": "na2co3",
    "sodium": "na", "sodium metal": "na", "metallic sodium": "na",
    "ammonia": "nh3", "liquid ammonia": "nh3",
    "dry diethyl ether": "dry ether", "dry et2o": "dry ether", "dry tetrahydrofuran": "dry thf",
    "p-toluenesulfonic acid": "tsoh", "p-toluenesulphonic acid": "tsoh",
    "aqueous ammonium chloride": "nh4cl(aq)", "aqueous nh4cl": "nh4cl(aq)", "nh4cl (aq)": "nh4cl(aq)",
    "aqueous ammonium chloride workup": "nh4cl(aq)", "aqueous nh4cl workup": "nh4cl(aq)",
    "phosphorus tribromide": "pbr3", "potassium tert-butoxide": "kotbu",
    "tert-butanol": "tbuoh", "ethane-1,2-diol": "ethylene glycol",
    "jones reagent": "jones", "jones reagent (aqueous chromic acid)": "jones",
    "chromium trioxide": "cro3",
    "platinum": "pt", "palladium": "pd", "disiamylborane": "sia2bh", "(sia)2bh": "sia2bh",
    "mild h3o+": "mild acid", "h3o+ mild": "mild acid",
    "strong h3o+": "strong acid", "h3o+ strong": "strong acid",
    "mild acidic workup": "mild acid", "mild acid workup": "mild acid",
    "hydrogen iodide": "hi", "hydroiodic acid": "hi", "sodium azide": "nan3",
    "sodium methanolate": "naome", "meona": "naome", "etona": "naoet",
    "silver oxide": "ag2o", "silver(i) oxide": "ag2o",
    "mec(=o)cl": "ch3cocl", "ch3c(=o)cl": "ch3cocl", "acetyl chloride": "ch3cocl",
    "ethanoyl chloride": "ch3cocl", "accl": "ch3cocl", "mecocl": "ch3cocl",
    "n-bromosuccinimide": "nbs",
    "lithium diisopropylamide": "lda",
    "excess ch3i": "excess mei", "excess methyl iodide": "excess mei",
    "ch3i (excess)": "excess mei", "mei (excess)": "excess mei",
    "dil h+": "dilute h+", "dil. h+": "dilute h+",
    "dil h3o+": "dilute h3o+", "dil. h3o+": "dilute h3o+",
    "osmium tetroxide": "oso4", "osmium tetraoxide": "oso4",
    "carbon dioxide": "co2", "dry ice": "co2",
    "formaldehyde": "h2c=o", "hcho": "h2c=o", "ch2o": "h2c=o",
    "sodium cyanoborohydride": "nabh3cn",
    "sodium tetrahydroborate": "nabh4", "sodium tetrahydridoborate": "nabh4",
    "lithium tetrahydridoaluminate": "lialh4", "lithium tetrahydroaluminate": "lialh4",
    "pyridinium chlorochromate": "pcc", "m-chloroperoxybenzoic acid": "mcpba",
    "3-chloroperoxybenzoic acid": "mcpba", "meta-chloroperbenzoic acid": "mcpba",
    "borane-tetrahydrofuran complex": "bh3-thf", "borane-thf complex": "bh3-thf",
    "aqueous acid workup": "h3o+", "aqueous acidic workup": "h3o+", "acidic workup": "h3o+",
    "acidic aqueous workup": "h3o+", "hydronium ion": "h3o+",
    "hydrobromic acid": "hbr",
    "aluminium chloride": "alcl3", "aluminum chloride": "alcl3",
    "aluminium trichloride": "alcl3", "aluminum trichloride": "alcl3",
    "methyl chloride": "ch3cl", "chloromethane": "ch3cl",
    "ethyl chloride": "etcl", "chloroethane": "etcl", "acetic anhydride": "ac2o",
    "mercuric sulfate": "hgso4", "mercury(ii) sulfate": "hgso4",
    "phosphoric acid": "h3po4",
    "hydrogen gas": "h2", "molecular hydrogen": "h2",
    "sodium iodide": "nai", "zinc": "zn", "aqueous acid": "h3o+",
    "water workup": "h2o", "a water workup": "h2o",
    "ultraviolet light": "hv", "uv light": "hv", "light (hv)": "hv",
    "thionyl chloride": "socl2",
    "n2h4": "nh2nh2", "dilute acid": "dilute h3o+", "dilute aqueous acid": "dilute h3o+",
}


def _component(part):
    part = part.replace("work-up", "workup")
    if re.fullmatch(r"(?:hgso4|mercuric sulfate|mercury\(ii\) sulfate) \((?:cat\.?|catalytic)\)", part):
        return "hgso4"
    if re.fullmatch(r"dilute (?:(?:aq\.?|aqueous) )?(?:hcl|hydrochloric acid)", part):
        return "dilute aqueous hcl"
    if re.fullmatch(r"(?:a )?(?:large )?excess (?:of )?(?:water|h2o)", part):
        return "excess water"
    if re.fullmatch(r"(?:excess (?:ac2o|acetic anhydride)|(?:ac2o|acetic anhydride) \(excess\))", part):
        return "excess ac2o"
    if part.startswith("excess ") or part.endswith(" (excess)"):
        body = part[7:] if part.startswith("excess ") else part[:-9]
        if _WORDS.get(body, body) == "lialh4":
            return "excess lialh4"
    part = re.sub(r"^anhydrous ", "dry ", part)
    if re.fullmatch(r"lindlar(?:['’]s)? (?:poisoned palladium )?(?:cat\.?|catalyst)", part):
        return "lindlar"
    support = re.fullmatch(r"(pd|pt|palladium|platinum) on (?:activated )?(?:carbon|charcoal)", part)
    if support:
        return _WORDS.get(support[1], support[1]) + "/c"
    phase = re.fullmatch(r"(na|sodium)\s*\(s\)|(nh3|ammonia)\s*\(l\)", part)
    if phase:
        return "na" if phase[1] else "nh3"
    if re.fullmatch(r"2(?:\.0)?\s+(?:(?:eq\.?|equivalents?)\s+)?(?:na|sodium)(?:⁰|\(0\))?", part):
        return "2 na"
    # The oxidation state is meaningful: do not collapse Pt(II) into Pt(0).
    metal = re.fullmatch(r"(pt|pd|na|platinum|palladium|sodium)\s*(?:\(0\)|⁰|°)", part)
    if metal:
        part = metal[1]
    modifier = r"(?:cat\.?|catalytic(?: amount)?)"
    catalytic = re.fullmatch(rf"(?:{modifier}\s+(.+)|(.+?)\s+(?:{modifier}|\({modifier}\)))", part)
    if catalytic:
        acid = catalytic[1] or catalytic[2]
        if _WORDS.get(acid, acid) in {"h2so4", "h3po4", "h+", "h3o+", "hcl", "tsoh", "p-tsoh"}:
            return "catalytic acid"
    return _WORDS.get(part, part)


def _tokens(stage):
    stage = re.sub(r"^oxidation with (?=(?:aqueous (?:sodium|potassium) hydroxide and )?"
                   r"(?:alkaline |basic )?(?:h2o2|hydrogen peroxide)\b)", "", stage)
    stage = re.sub(r"\baq\.?\s+(?=naoh|koh|nh4cl|ammonium chloride|sodium hydroxide|potassium hydroxide)",
                   "aqueous ", stage)
    if re.fullmatch(r"(?:excess (?:ammonia|nh3)|(?:ammonia|nh3) in excess)", stage):
        return ("excess nh3",)
    stage = re.sub(r"^heat with ", "heat, ", stage)
    stage = re.sub(r" under reflux$", ", reflux", stage)
    stage = re.sub(r"^(?:acidify|acidification) with (dilute )?(?:hydrochloric acid|hcl)$",
                   r"\1aqueous hcl", stage)
    stage = re.sub(r"^(hydrogen peroxide|h2o2) in aqueous ", r"\1, aqueous ", stage)
    stage = re.sub(r"\baqueous (sodium hydroxide|potassium hydroxide|naoh|koh)\b", r"h2o, \1", stage)
    stage = re.sub(r"\b(naoh|koh)\s*\(aq\)", r"h2o, \1", stage)
    stage = re.sub(r"\b(naoh|koh|sodium hydroxide|potassium hydroxide) and (hydrogen peroxide|h2o2)$",
                   r"\1, \2", stage)
    stage = re.sub(r"^(zn|zinc) and (water|h2o)$", r"\1, \2", stage)
    # Only an explicit radical initiator is equivalent to the ROOR role.
    # Hydrogen peroxide and unspecified oxidants are distinct components.
    stage = re.sub(r"(?: and | in the presence of |,\s*)(?:an? )?(?:organic |dialkyl )?"
                   r"peroxide (?:radical )?initiator(?=,| and |$)", ", roor", stage)
    stage = re.sub(r"\broor and (heat|light|hv)$", r"roor, \1", stage)
    peroxide = re.fullmatch(r"(?:alkaline|basic) (?:hydrogen )?peroxide \((naoh|koh)\)", stage)
    if peroxide:
        return "h2o2", peroxide[1]
    stage = re.sub(r"^(methanolic|ethanolic) (.+)$", lambda m: (
        "meoh" if m[1] == "methanolic" else "etoh") + ", " + m[2], stage)
    stage = re.sub(r"\b(?:dilute )?aqueous (sulfuric acid|sulphuric acid|h2so4)\b", r"h2o, \1", stage)
    stage = re.sub(r"\b(?:cat\.?|catalytic) (hgso4|mercuric sulfate|mercury\(ii\) sulfate)\b", r"\1", stage)
    stage = re.sub(r"^(h2|hydrogen(?: gas)?|molecular hydrogen) (?:over|with) ", r"\1, ", stage)
    if stage in {"alkaline peroxide", "alkaline hydrogen peroxide", "basic hydrogen peroxide"}:
        return ("h2o2", "oh-")
    # A light or heat annotation often follows the reagent without a comma.
    stage = re.sub(r"^(br2|cl2|nbs|bromine|chlorine|n-bromosuccinimide)\s+"
                   r"(hv|hν|light|uv light|heat|δ)$", r"\1, \2", stage)
    # Keep catalyst support and charges intact, including H+ and H3O+.
    stage = re.sub(r"\b(pd|pt)\s*/\s*c\b", r"\1-c", stage)
    # Keep numeric locants together (e.g. 3,3,3-trifluoropropene).
    parts = re.split(r"\s*(?:/|(?<!\d),|,(?!\d+(?:,\d+)*-))\s*|\s+\+\s+|\s+in\s+", stage)
    tokens = [_component(p) for p in parts]
    if "h2so4(aq)" in tokens:
        tokens[tokens.index("h2so4(aq)")] = "h2so4"
        if "h2o" not in tokens:
            tokens.append("h2o")
    return tuple(sorted(tokens))


def _stages(label):
    if label == "9-bbn/h2o2":
        return (("9-bbn",), ("h2o2",))
    # A workup describes the operation after ozone. Preserve direction:
    # never sort it into the initial mixture or drop additional reagents.
    ozone = re.fullmatch(
        r"(?:(reductive|oxidative) ozonolysis|(?:o3|ozone|ozonolysis)"
        r"(?:,\s*| (?:with|and|then) )(reductive|oxidative) work-?up)", label)
    if ozone:
        return (("o3",), ((ozone[1] or ozone[2]) + " workup",))
    return tuple(_mixture_tokens(stage) for stage in label.split(" then "))


_ROMAN = ("i", "ii", "iii", "iv", "v", "vi", "vii", "viii")
_MARKER = re.compile(
    r"(?:^|[;,]\s*|\s+)(?:\((\d+|[iv]+|[a-h])\)|(\d+|[iv]+)[.)](?!\d))\s*", re.IGNORECASE)


def _ordered(label):
    """Read complete stages without confusing 1.0 equivalents with step 1."""
    label = re.sub(r"[,;]?\s+(?:followed\s+by|then)\s+", " then ", label, flags=re.IGNORECASE)
    markers = list(_MARKER.finditer(label))
    if markers and markers[0].start() == 0:
        stages = []
        for i, marker in enumerate(markers):
            number = (marker[1] or marker[2]).lower()
            if i == 0:
                decimal, alphabetic = number.isdecimal(), number == "a"
            if alphabetic:
                if number != chr(ord("a") + i):
                    return label
            elif decimal:
                if number != str(i+1):
                    return label
            elif i >= len(_ROMAN) or number != _ROMAN[i]:
                return label
            end = markers[i+1].start() if i+1 < len(markers) else len(label)
            stage = label[marker.end():end].strip()
            if i+1 < len(markers):
                stage = re.sub(r"\s*(?:→|->|\bthen)$", "", stage).strip()
            if not stage:
                return label
            stages.append(stage)
        if len(stages) > 1:
            label = " then ".join(stages)
    return re.sub(r"\s*(?:;|→|->)\s*", " then ", label)


_ACTION = re.compile(
    r"(?P<verb>treat(?:ing)?|react(?:ing)?|mix(?:ing)?|reduc(?:e|ing)|oxidiz(?:e|ing)|protect|shake|"
    r"heat(?:ing)?|warm(?:ing)?|stir(?:ring)?|reflux(?:ing)?|(?:complete )?(?:the )?(?:reduction|oxidation|treatment|reaction|opening)(?: of)?)"
    rf"(?: {_SUBJECT})? with (.+)", re.I)
_PASSIVE = re.compile(
    rf"{_SUBJECT} (?:is |was )?(treated|reacted|mixed|stirred|reduced|oxidized|opened|heated(?: under reflux)?|refluxed|reacts|allowed to react|exposed)"
    r" (?:with|in|to) (.+)", re.I)
_ADDITION = re.compile(rf"(?:(?:add|adding) {_SUBJECT} to |{_SUBJECT} is added (?:slowly )?to )(.+)", re.I)
_UPTAKE = re.compile(rf"{_SUBJECT} (?:takes up|absorbs) (.+?) (?:over|using) (.+)", re.I)
_HYDROGENATION = re.compile(rf"{_SUBJECT} (?:is|was) hydrogenated (?:over|using) (.+)", re.I)


def _check_subject(subject, substrate):
    """A named substrate class must agree with the drawing."""
    if not subject or subject.lower() in {"substrate", "compound", "reactant", "structure", "molecule"}:
        return
    from .core import molecule
    from ._reactivity import _features
    from rdkit import Chem

    mol = molecule(substrate)
    features = _features(mol)
    subject = subject.lower()
    if subject == "cyclic ketone" and any(mol.GetAtomWithIdx(site[1]).IsInRing()
                                           for site in features.get("ketone", ())):
        return
    if subject in {"cyclic ketal", "cyclic acetal"}:
        center = "[C;H0]([#6])([#6])" if subject == "cyclic ketal" else "[CX4]"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[OX2;H0]@" + center + "@[OX2;H0]")):
            return
    if subject == "single stereoisomer":
        sites = Chem.FindPotentialStereo(mol)
        if sites and all(site.specified == Chem.StereoSpecified.Specified for site in sites):
            return
    if subject == "stereoisomer" and (
            any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())
            or any(b.GetStereo() in {Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ} for b in mol.GetBonds())):
        return
    feature = {"epoxide": "strained epoxide", "acetal": "acetal or ketal",
               "ketal": "acetal or ketal"}.get(subject, subject)
    if feature in features:
        return
    if subject in {"mesylate", "tosylate"} and "sulfonate" in features:
        group = "[CH3]" if subject == "mesylate" else "c1ccc(C)cc1"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4]OS(=O)(=O)" + group)):
            return
    if subject in {"acid chloride", "acyl chloride"} and any(mol.GetAtomWithIdx(x).GetAtomicNum() == 17
                                          for _, _, x in features.get("acid halide", ())):
        return
    halide = re.fullmatch(r"(?:(primary|secondary|tertiary|alkyl|benzylic) )?(bromide|iodide|chloride)", subject)
    if halide:
        hydrogens = {"primary": 2, "secondary": 1, "tertiary": 0}.get(halide[1])
        symbol = {"bromide": "Br", "iodide": "I", "chloride": "Cl"}[halide[2]]
        for c, x in features.get("alkyl electrophile", ()):
            if halide[1] == "benzylic" and not any(
                    site == c for _, site, _ in features.get("benzylic leaving group", ())):
                continue
            if ((hydrogens is None or mol.GetAtomWithIdx(c).GetTotalNumHs() == hydrogens)
                    and mol.GetAtomWithIdx(x).GetSymbol() == symbol):
                return
    if subject in {"alkyne", "alkene", "diene"}:
        bonds = mol.GetSubstructMatches(Chem.MolFromSmarts("C#C" if subject == "alkyne" else "C=C"))
        if len(bonds) >= (2 if subject == "diene" else 1):
            return
    raise ValueError(f"Unsupported or conflicting substrate description: {subject}. Check the drawing.")


def _instruction(label, supplied, substrate):
    """Peel off task language, leaving every chemical clause for strict matching."""
    if not isinstance(label, str):
        return label, []
    text, notes = _output_clause(" ".join(label.split()), substrate, _check_subject)
    # Preserve both complete operations. Never split decimals or delete a
    # sentence just because it follows an accepted reagent.
    subsequent = re.fullmatch(r"(.+)\. ([^.;]+?) (?:is|was) then added[.]?", text, re.I)
    if subsequent:
        text = f"{subsequent[1]} then {subsequent[2]}"
        notes.append("The second addition is a separate stage.")
    # A drawing reference can frame the entire question or just the
    # conditions. Validate the named class before removing either frame.
    frame = re.fullmatch(rf"for {_SUBJECT}, (.+)", text, re.I)
    if frame and _REQUEST.match(frame[2]):
        _check_subject(frame[1], substrate)
        text = frame[2]
    scope = re.fullmatch(r"(ignoring stereochemistry|showing stereochemistry), (.+)", text, re.I)
    if scope and _REQUEST.match(scope[2]):
        notes.append("Output requested: " + scope[1])
        text = scope[2]
    request = _REQUEST.match(text)
    if request:
        text = text[request.end():]
        notes.append("Requested output: " + (request["scope"] or request[0].strip(" :")) +
                     ". No preference inferred from the request.")
        reference = re.fullmatch(rf"{_SUBJECT} (?:following|upon|by|when|after|on|and) (.+)", text, re.I)
        if reference:
            _check_subject(reference[1], substrate)
            text = reference[2]
    hydration = re.fullmatch(rf"hydration of {_SUBJECT} in (aqueous [a-z]+ acid) with (.+?)[.?]?", text, re.I)
    if hydration:
        _check_subject(hydration[1], substrate)
        text = f"{hydration[3]} in {hydration[2]}"
        notes.append("Hydration requested; use the stated catalyst and aqueous acid.")
    warmed = re.fullmatch(rf"{_SUBJECT} is (?:heated|warmed) to (\d+(?:\.\d+)?\s*°C) with (.+?)[.?]?", text, re.I)
    if warmed and float(warmed[2].split("°")[0]) > 25 and " then " not in _ordered(warmed[3].lower()):
        _check_subject(warmed[1], substrate)
        text = f"{warmed[3]} at {warmed[2]}"
        notes.append("The stated temperature is the heating target; no ramp or duration inferred.")
    uptake = _UPTAKE.fullmatch(text) or _HYDROGENATION.fullmatch(text)
    if uptake:
        _check_subject(uptake[1], substrate)
        if uptake.re is _HYDROGENATION:
            text = f"H2, {uptake[2]}"
            notes.append("Assume molecular hydrogen from the hydrogenation instruction; dose unspecified.")
        else:
            text = f"{uptake[2]}, {uptake[3]}"
            notes.append("Read the stated uptake and catalyst; no conversion inferred.")
    action = _ACTION.fullmatch(text)
    passive = _PASSIVE.fullmatch(text)
    addition = _ADDITION.fullmatch(text)
    incoming = None if action or passive or addition else _reagent_first(text, substrate, _check_subject)
    if incoming:
        text = incoming
        notes.append("Read the reagent and conditions around the drawing reference.")
    if action or passive:
        verb, subject, body = action.groups() if action else (passive[2], passive[1], passive[3])
        _check_subject(subject, substrate)
        text = body.removesuffix(".").removesuffix("?")
        aqueous = re.fullmatch(r"(?:a )?(?:large )?excess of water under acidic conditions( on heating)?", text, re.I)
        if aqueous:
            text = "excess water, H3O+" + (", heat" if aqueous[1] else "")
            notes.append("Acidic water represented by hydronium; acid concentration unspecified.")
        if verb.lower().startswith(("heat", "warm", "reflux")):
            acidified = re.fullmatch(r"(.+?) and (?:the mixture is )?then acidified", text, re.I)
            if acidified:
                text = acidified[1]
                if _stages(text.lower()) not in {(("h2o", "naoh"),), (("h2o", "koh"),)}:
                    return label, []
            if " then " in _ordered(text.lower()):
                return label, []
            isolation = re.fullmatch(r"(.+?), cool,? and acidify with (cold )?(.+)", text, re.I)
            if isolation:
                text = isolation[1]
            target = re.search(r" at (\d+(?:\.\d+)?)\s*°C$", text, re.I)
            if target and "reflux" not in verb.lower():
                if float(target[1]) <= 25:
                    return label, []
                notes.append("Heating to the stated temperature; no duration inferred.")
            else:
                text += ", reflux" if "reflux" in verb.lower() else ", heat"
            if acidified:
                text += " then H3O+"
                notes.append("Assume acidification supplies sufficient hydronium after heated aqueous base.")
            if isolation:
                text += " then " + isolation[3] + (", cold" if isolation[2] else "")
                notes.append("Cool before acidification. Heating belongs to the first stage.")
        notes.append("Read the reagent clause after the reaction instruction.")
    if addition:
        _check_subject(addition[1] or addition[2], substrate)
        if "added slowly" in text.lower():
            notes.append("Slow addition specified; no rate inferred.")
        text = addition[3]
        notes.append("The drawn reactant is added to the stated reagent.")
    if action or passive or request or addition or incoming or uptake:
        text = text.removesuffix("?").removesuffix(".")
        text = re.sub(r"^(?:addition of|adding|treatment with|reaction with|exposure to) ", "", text, flags=re.I)
        text = re.sub(r"\s+degrees? Celsius\b", " °C", text, flags=re.I)
        text = re.sub(r"\bminus (?=\d)", "-", text, flags=re.I)
        text = re.sub(r"\b(one|two) equivalents? of ", r"\1 equivalent ", text, flags=re.I)
        text = re.sub(r"^(?:a )?(?:large )?excess of ", "excess ", text, flags=re.I)
        text = re.sub(r" in anhydrous ", " in dry ", text, flags=re.I)
        text = re.sub(r"(?i)(?:,? (?:and )?then |,? followed by | before (?=aqueous workup$)|"
                      r" and (?:carefully )?work(?:ed|ing)? up with |"
                      r" and subsequent oxidation with (?=(?:alkaline |basic )?(?:hydrogen peroxide|H2O2)\b)|"
                      r" and subsequent hydrolysis with (?=(?:water|H2O)\b)|"
                      r" and the mixture is (?:then )?quenched with )(?:add(?:ing)? |use |treat(?:ed)? with |an? |with |"
                      r"quench(?:ing|ed)? with |work(?:ing|ed)? up with |"
                      r"hydrolyze (?:the )?intermediate with (?=(?:dilute |aqueous |water|H3O)))?", " then ", text)
        text = re.sub(r"(?i)\s+and (?=(?:catalytic|cat\.) )", ", ", text)
        text = re.sub(r"(?i), (?:showing|including) (?:configuration|stereochemistry)$", "", text)
        text = re.sub(r" for (?:a )?thermal cycloaddition(?=, heat$)", "", text, flags=re.I)
        workup = re.fullmatch(r"(.+ then )(.+) for (?:the |a )?(reductive|oxidative) work-?up", text, re.I)
        if workup:
            token = _component(workup[2].lower())
            kind = {"me2s": "reductive", "h2o2": "oxidative"}.get(token)
            if kind and kind != workup[3].lower():
                raise ValueError("Conflicting workup reagent and redox description.")
            if kind:
                text = workup[1] + workup[2]
    brief = re.fullmatch(r"(?:brief exposure to (.+)|(.+),\s*(?:short reaction|brief exposure))", text, re.I)
    if brief:
        body = brief[1] or brief[2]
        if re.search(r"\b(?:NaBH4|sodium borohydride)\b", body, re.I) and " then " not in _ordered(body):
            if re.search(r" at (?:0|[1-9]|10) °C$", body, re.I):
                body = re.sub(r" in cold ", " in ", body, flags=re.I)
            text = body
            notes.append("Brief exposure specified. No reaction time or conversion inferred.")
    dry = re.fullmatch(r"(.+?)(?:,\s*remove (?:H2O|water)| while (?:continuously )?removing water)", text, re.I)
    if dry and "ethylene glycol" in dry[1].lower() and " then " not in _ordered(dry[1]):
        text = dry[1]
        notes.append("Water removal specified during condensation.")
    ambient = re.fullmatch(rf"(.+?)(?:,\s*|\s+at\s+){_AMBIENT}", text, re.I)
    if ambient:
        if supplied is not None and not _is_ambient(supplied):
            raise ValueError("Conflicting temperature labels: room temperature and supplied value.")
        text = ambient[1]
        if re.search(r"\b(?:then|followed by|heat|reflux|cold)\b|[;→]|\d[.)]\s|\d\s*°?\s*C\b", text, re.I):
            return label, []
        notes.append("Room temperature specified; no exact temperature inferred.")
    return (text, notes) if notes else (label, [])


_DEGREES = r"[+−-]?\d+(?:\.\d+)?"
_AMBIENT = r"(?:r\.?t\.?|room temperature)"
_FIXED = re.compile(
    rf"(.+?)(?:,\s*|\s+at\s+|\s+(?={_DEGREES}\s*°))({_DEGREES})\s*°?\s*C", re.I)
_RAMP_LINK = re.compile(
    rf"(?<![\w.+−-])(?P<start>{_DEGREES})(?P<unit>\s*°C)?"
    r"(?:\s*(?:→|->)\s*|,? (?:and )?(?:then )?(?:(?:allow(?:ed)?|let) "
    r"(?:(?:the mixture|the solution|it) )?(?:to )?)?warm(?:ed|ing)? to )"
    rf"(?P<end>{_DEGREES}\s*°C|{_AMBIENT})(?=$|[\s,;])", re.I)
_WARMING = re.compile(
    rf"(?:,\s*| )(?:(?:at|from|as the mixture warms from) )?(?P<start>{_DEGREES})\s*°C"
    rf" to (?:(?P<end>{_DEGREES})\s*°C|{_AMBIENT})$", re.I)


def _ramp_links(label):
    """Protect temperature arrows from stage splitting; share °C only between two numbers."""
    if not isinstance(label, str) or "°" not in label:
        return label

    def replace(match):
        if not match["unit"] and "°" not in match["end"]:
            return match[0]
        return f"{match['start']} °C to {match['end']}"

    return _RAMP_LINK.sub(replace, label)


def _is_ambient(value):
    return isinstance(value, (int, float)) and 18 <= value <= 25


def _celsius(text):
    return float(text.replace("−", "-"))


def _warming(first, later, match, supplied):
    """Read a bounded program without assigning a single reaction temperature."""
    start = _celsius(match["start"])
    body = first[:match.start()].rstrip()
    if supplied is not None or re.search(
            r"°|\d\s*C\b|\b(?:rt|heat|reflux|cold|room temperature)\b", body, re.I):
        raise ValueError("Conflicting temperature labels: specify the first-stage warming program only once.")
    if not body or not 0 <= start < 18:
        raise ValueError("Unsupported warming program. Use a start from 0 to below 18 °C, then room temperature.")
    program = {"stage": 1, "start_c": start}
    if match["end"]:
        end = _celsius(match["end"])
        if not _is_ambient(end):
            raise ValueError("Unsupported warming endpoint. Use room temperature or 18–25 °C.")
        program["end_c"] = end
    else:
        program["end"] = "room temperature"
    # Only a single explicit quench or oxidation may carry an ambient temperature.
    if " then " not in later and (workup := _FIXED.fullmatch(later)):
        degrees = _celsius(workup[2])
        if not _is_ambient(degrees) or "°" in workup[1]:
            raise ValueError("Unsupported workup temperature after warming.")
        later = workup[1]
        program["workup_c"] = degrees
    return body, later, program


def _program_text(program):
    end = f"{program['end_c']:g} °C" if "end_c" in program else program["end"]
    text = f"Stage 1: {program['start_c']:g} °C → {end}"
    if "workup_c" in program:
        text += f"; stage 2 workup: {program['workup_c']:g} °C"
    return text


def _temperature(label, supplied):
    """Separate first-stage fixed and warming conditions before resolving a profile."""
    if not isinstance(label, str):
        return label, supplied, [], None
    stage, separator, later = _ordered(label.strip()).partition(" then ")
    if ramp := _WARMING.search(stage):
        body, later, program = _warming(stage, later, ramp, supplied)
        return body + separator + later, None, [], program
    match = _FIXED.fullmatch(stage)
    temperature = _celsius(match[2]) if match else supplied
    # Some profiles lose the heat cue on normalization, notably thermal
    # bromination sharing a propagation cycle with light initiation.
    first = set(_stages((match[1] if match else stage).lower())[0])
    mixture = first - {"heat", "reflux"}
    acid_medium = (len(mixture) == 2 and mixture & {"h2o", "etoh", "meoh"}
                   and mixture & {"h+", "h2so4", "catalytic acid", "h3o+"})
    heated_base = bool(mixture & {"koh", "naoh"} and mixture & {"etoh", "meoh", "h2o"})
    if mixture != first and (heated_base or acid_medium or mixture in (
            {"h2o", "h2so4", "hgso4"}, {"nai", "dry acetone"}, {"nai", "acetone"},
            {"h3o+"}, {"br2"}, {"naoet", "etoh"}, {"naome", "meoh"}, {"kotbu", "tbuoh"},
            {"nh2nh2", "koh", "ethylene glycol"})):
        if isinstance(temperature, (int, float)) and temperature <= 25:
            raise ValueError("Conflicting temperature labels: heating and a cold or ambient first stage.")
    if not match:
        return label, supplied, [], None
    if supplied is not None and (isinstance(supplied, bool) or supplied != temperature):
        raise ValueError("Conflicting temperature labels.")
    return match[1].strip() + separator + later, temperature, [f"Explicit reaction temperature: {temperature:g} °C."], None


@lru_cache(maxsize=128)
def _registered_stages(key):
    """Cache immutable stage tuples, never user requests or enabled profiles."""
    return _stages(key.lower())


def _ordered_profile(stages):
    # Only registry entries declaring an actual sequence. A slash in a
    # single-stage alias does not authorize reversing addition and workup.
    if len(stages) < 2:
        return None
    from .prediction import _profiles
    matches = [key for key in _profiles if " then " in key and _registered_stages(key) == stages]
    if len(matches) == 1:
        return matches[0]
    return None


def _equivalents(token):
    """Separate an explicit amount from a single component, without deciding extent."""
    unit = r"(?:eq|equiv|equivalents?)\.?"
    number = r"(one|two|\d+(?:\.\d+)?)"
    if suffix := re.fullmatch(rf"(.+?) \({number} {unit}\)", token):
        name, quantity = suffix.groups()
    elif prefix := re.fullmatch(rf"{number} {unit} (?:of )?(.+)", token):
        quantity, name = prefix.groups()
    else:
        return None
    return name, {"one": "1", "two": "2"}.get(quantity, quantity)


def _amount(label):
    """Retain explicit extent; a numerical dose is not generally equivalent to excess."""
    unit = r"(?:eq|equiv|equivalents?)\.?"
    label = re.sub(rf"\b(one|two)(?=\s+{unit}\b)", lambda m: "1" if m[1] == "one" else "2", label)
    prefix = re.fullmatch(rf"([12])(?:\.0+)?\s*{unit}\s+(.+)", label)
    suffix = re.fullmatch(rf"(.+?)\s*\(([12])(?:\.0+)?\s*{unit}\)", label)
    if not prefix and not suffix:
        return None
    amount, name = prefix.groups() if prefix else suffix.groups()[::-1]
    hx = _WORDS.get(name, name)
    if amount == "1" and hx in {"cac2", "calcium carbide"}:
        from ._condition_products import _CARBIDE
        return _CARBIDE
    if hx in {"br2", "cl2"} and amount == "1":
        return "Br2" if hx == "br2" else "Cl2"
    if hx == "hi" and amount == "1":
        return "HI"
    if hx in {"hcl", "hbr"}:
        key = "HBr" if hx == "hbr" else "HCl"
        return key if amount == "1" else key + " (excess)"
    return None


# Only simultaneous, chemically interchangeable orderings. Workups never
# enter this table, even when the registry uses a slash as shorthand.
_MIXTURES = {
    _tokens(key.lower()): key for key in (
        "Br2/FeBr3", "Cl2/FeCl3", "HNO3/H2SO4", "SO3/H2SO4", "HBr/ROOR",
        "CH3Cl/AlCl3", "EtCl/AlCl3", "CH3COCl/AlCl3", "Ac2O/AlCl3", "CO/HCl/AlCl3",
        "NaBH4/CeCl3", "Fe/HCl", "NaNO2/HCl", "Zn(Hg)/HCl", "Na/NH3",
        "D2/Pd-C", "H2SO4/heat", "H3PO4/heat",
        "HBF4/heat", "SOCl2/pyridine", "TBSCl/imidazole", "NH2NH2/KOH/heat",
        "NBS/hv", "Br2/hv", "Cl2/hv", "MeOH/H+", "EtOH/H+", "HgSO4/H2SO4/H2O",
    )
}
_MIXTURES[_tokens("h2,lindlar")] = "Lindlar"
_MIXTURES[_tokens("excess h2,lindlar")] = "Lindlar"
# Bare metal names need a separate support assumption in the report.
_BARE_SURFACES = {}
for metal in ("Pd", "Pt"):
    for gas, suffix in (("h2", ""), ("excess h2", " (excess)")):
        profile = f"H2/{metal}-C{suffix}"
        _BARE_SURFACES[(gas, metal.lower())] = profile
        _MIXTURES[(gas, metal.lower() + "/c")] = profile
_MIXTURES[("2 na", "nh3")] = "Na/NH3"
for energy in ("hv", "heat"):
    _MIXTURES[tuple(sorted(("hbr", "roor", energy)))] = "HBr/ROOR"
_SOLVATED = {
    "lda": ("LDA", {"ether", "dry ether", "thf", "dry thf"}),
    "nabh4": ("NaBH4", {"meoh", "etoh", "thf"}),
    "lialh4": ("LiAlH4", {"ether", "dry ether", "thf", "dry thf"}),
    "br2": ("Br2", {"dcm", "ccl4", "h2o"}),
    "cl2": ("Cl2", {"dcm", "ccl4", "h2o"}),
    "mcpba": ("mCPBA", {"dcm"}), "pcc": ("PCC", {"dcm"}),
    "tbaf": ("TBAF", {"thf"}), "tscl": ("TsCl", {"pyridine"}),
    "pbr3": ("PBr3", {"ether", "dry ether", "dcm"}),
    "jones": ("Jones", {"acetone"}),
}


def _mixture_tokens(stage):
    """Accept spaces as separators only for complete simultaneous mixtures."""
    original = _tokens(stage)
    if not all(original) or not any(" " in part for part in original):
        return original
    # Keep multiword names, metal amounts and catalyst supports intact.
    # A single unrecognized component vetoes the whole interpretation.
    expanded = []
    for part in original:
        words = part.split()
        while words:
            for size in range(min(4, len(words)), 0, -1):
                phrase = " ".join(words[:size])
                token = _component(phrase)
                if size == 1 or phrase in _WORDS or token != phrase or phrase in {"2 na", "excess h2"}:
                    expanded.append(token)
                    del words[:size]
                    break
            if len(expanded) > 3:
                return original
    mixture = tuple(sorted(expanded))
    if mixture in _MIXTURES or mixture in _BARE_SURFACES or (len(mixture) == 2 and any(
            key in mixture and mixture[1 - mixture.index(key)] in media
            for key, (_, media) in _SOLVATED.items())):
        return mixture
    return original


def _match(stages):
    """Return (profile, stated medium) only when every token has a role."""
    first, *later = stages
    if not later:
        if first == ("nabh4",):
            return "NaBH4", ""
        for medium in ("etoh", "etoac"):
            if first == (medium, "h2", "lindlar"):
                return "Lindlar", medium
        if first == ("excess ac2o", "pyridine"):
            return "Ac2O (excess)/pyridine", "pyridine"
        if len(first) == 2 and "ethylene glycol" in first and set(first) & {
                "tsoh", "ptsa", "p-tsoh", "catalytic acid", "h+"}:
            return "ethylene glycol/H+", ""
        components = set(first)
        thermal = components & {"heat", "reflux"}
        if len(components) == len(first) and len(thermal) <= 1:
            active = components - thermal
            if active in ({"acetone", "nai"}, {"dry acetone", "nai"}):
                return ("NaI/acetone/heat" if thermal else "NaI/acetone"), "acetone"
            if thermal and active == {"h2o", "h2so4", "hgso4"}:
                return "HgSO4/H2SO4/H2O", "water"
        if first == ("acetone", "cro3", "h2o", "h2so4"):
            return "Jones", "acetone"
        if first == ("ethylene glycol", "heat", "koh", "nh2nh2"):
            return "NH2NH2/KOH/heat", "ethylene glycol"
        if len(first) == 3 and set(first) & {"heat", "reflux"}:
            if set(first) & {"naoh", "koh"} and set(first) & {"meoh", "etoh"}:
                return "NaOH", "EtOH" if "etoh" in first else "MeOH"
            for base, medium in (("NaOMe", "MeOH"), ("NaOEt", "EtOH"), ("KOtBu", "tBuOH")):
                if {base.lower(), medium.lower()} <= set(first):
                    return base, medium
    if not later and first == ("heat", "meoh"):
        return "MeOH/heat", ""
    if later and {"tscl", "mscl"}.intersection(first):
        from ._cyanide_stages import _chain_key
        if chain := _chain_key(stages):
            return chain, ""
    if not later and first in {("h+", "h2c=o"), ("catalytic acid", "h2c=o")}:
        return "H2C=O, H+", ""
    if not later and first in _MIXTURES:
        return _MIXTURES[first], ""
    if not later and first in {("ch2i2", "zn-cu"), ("ch2i2", "ether", "zn-cu")}:
        return "ICH2ZnI/ether", "ether" if "ether" in first else ""
    if not later and (first in {("catalytic acid", "etoh"), ("catalytic acid", "meoh"),
                                ("etoh", "h2so4"), ("h2so4", "meoh")}
                      or (len(first) == 3 and set(first) & {"meoh", "etoh"}
                          and set(first) & {"h+", "h2so4", "catalytic acid"}
                          and set(first) & {"heat", "reflux"})):
        alcohol = "EtOH" if "etoh" in first else "MeOH"
        return alcohol + "/H+", alcohol
    if profile := _ordered_profile(stages):
        return profile, ""
    if len(later) > 1:
        return None
    if later:
        last, = later
        if (len(first) == 3 and "h2o" in first and set(first) & {"naoh", "koh"}
                and set(first) & {"heat", "reflux"} and (len(last) == 1 or
                (len(last) == 2 and last[0] == "cold"))):
            # Strongly acidic isolation of ordinary carboxylic acids only.
            # A pH annotation on another operation is not a generic quench.
            if last[-1] in {"h3o+", "h+", "dilute h3o+", "dilute aqueous hcl", "aqueous hcl"} or re.fullmatch(
                    r"(?:aqueous )?(?:hcl|hydrochloric acid) to ph (?:[01](?:\.\d+)?|2(?:\.0+)?)", last[-1]):
                return "NaOH/H2O then H3O+", "water"
        if first == ("co2",) and last in {("h3o+",), ("h+",), ("dilute h+",), ("mild acid",)}:
            return "CO2/H3O+", ""
        if first in {("etoh", "nan3"), ("meoh", "nan3")} and last == ("h2o", "heat"):
            return "NaN3 then H2O/heat", "EtOH then water" if "etoh" in first else "MeOH then water"
        for base, alcohol in (("NaOEt", "EtOH"), ("NaOMe", "MeOH")):
            if (first == (alcohol.lower(), base.lower())
                    and last in {("h3o+",), ("mild acid",), ("cold", "dilute h3o+"),
                                 ("cold dilute h3o+",), ("dilute h3o+",)}):
                return base + " then H3O+", alcohol
        if first in {("hg(oac)2", "h2o"), ("h2o", "hg(oac)2", "thf")} and last == ("nabh4",):
            return "Hg(OAc)2 then NaBH4", "water" if len(first) == 2 else "THF/H2O"
        if first in {("o3",), ("ozonolysis",), ("dcm", "o3"), ("dcm", "ozonolysis")}:
            medium = "DCM" if "dcm" in first else ""
            if last in {("me2s",), ("reductive workup",), ("h2o", "zn")}:
                return "O3/Me2S", medium
            if last in {("h2o2",), ("oxidative workup",)}:
                return "O3/H2O2", medium
        if last in {
                tuple(sorted(("h2o2", base, *water)))
                for base in ("naoh", "oh-", "koh") for water in ((), ("h2o",))}:
            if first in {("bh3",), ("bh3-thf",), ("bh3", "thf")}:
                return "BH3", "THF" if first != ("bh3",) else ""
            solvents = {"thf", "dry thf", "ether", "dry ether"}
            reagents = [token for token in first if token not in solvents]
            if len(first) <= 2 and len(reagents) == 1:
                donor, quantity = _equivalents(reagents[0]) or (reagents[0], "1")
                if donor == "9-bbn" and float(quantity) == 1:
                    return "9-BBN/H2O2", next((token for token in first if token in solvents), "")
        if last == ("nh4cl(aq)",) and "nabh4" not in first:
            return None
        if last not in {("workup",), ("aqueous workup",), ("h3o+",), ("h2o",), ("nh4cl(aq)",),
                        ("h+",), ("dilute h+",), ("dilute h3o+",), ("mild acid",)}:
            return None
        if first == ("dibal-h",):
            return "DIBAL-H", ""
    for reagent, (key, media) in _SOLVATED.items():
        if later and reagent not in {"nabh4", "lialh4"}:
            continue
        if later and first == (reagent,):
            return key, ""
        if len(first) == 2 and reagent in first:
            medium = first[1 - first.index(reagent)]
            if medium in media:
                return key, {"h2o": "water", "dcm": "DCM", "thf": "THF",
                             "meoh": "MeOH", "etoh": "EtOH"}.get(medium, medium)
    return None
