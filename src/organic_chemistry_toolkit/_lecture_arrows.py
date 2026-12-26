"""Conditions for the specific structures drawn in the two course collections."""

# One label per transition; | separates independent branches. Where no
# reagent enters, identify the chemical event instead of repeating a feed.
_labels = {
    "CHMB41": {
        "2": {"10": "OH⁻"},
        "5": {"34–39": "H₃O⁺"},
        "6": {
            "16": "HBr;1,2-C shift;Br⁻",
            "32–36": "Hg(OAc)₂;H₂O;H₂O, −H⁺;NaBH₄",
            "47–48": "H₂O, fumarase",
            "50–51": "CH₃CO₃H",
            "56–58": "H₂, metal catalyst",
        },
        "7": {
            "16–18": "HBr;Br⁻;HBr;Br⁻",
            "20": "Br₂;Br₂",
            "30–31": "H₂, Lindlar catalyst",
            "32–33": "Na, liquid NH₃;NH₃;Na;NH₃",
        },
        "9": {"118–120": "−Br⁻;H₂O;H₂O, −H⁺|−Br⁻;resonance;H₂O;H₂O, −H⁺|−Br⁻;resonance;MeOH, E1"},
        "10": {
            "13": "SOCl₂;pyridine;Cl⁻",
            "30–32": "H₂SO₄, heat;H₂O, elimination;H₃O⁺;H₂O, −H⁺",
            "33–36": "POCl₃, pyridine;pyridine, E2",
            "43–45": "HI;C–O cleavage;I⁻",
            "46–47": "HI;I⁻|HI;I⁻;excess HI;I⁻",
            "50–52": "H₃O⁺;H₂O;H₂O, −H⁺",
        },
    },
    "CHMB42": {
        "1": {
            "17": "strong base",
            "34": "Cl₂, FeCl₃;FeCl₄⁻",
            "36–38, 43": "H₂SO₄;−H₂O;benzene;HSO₄⁻",
            "39–43": "SO₃, H₂SO₄;HSO₄⁻;H⁺",
            "44–50": "AlCl₃;benzene;1. AlCl₄⁻\n2. H₂O",
        },
        "2": {
            "43–44": "NaNO₂, HCl\n0–5 °C;−H⁺;proton transfer;H⁺, −H₂O;CuCl, −N₂;Cu(II) chloride",
            "45–46": "phenoxide;−H⁺;H⁺ workup",
            "46": "Fe, HCl;reduction;reduction, workup;NaNO₂, HCl\n0–5 °C;H⁺, −H₂O;H₂O, warm",
        },
        "3": {
            "8–25": "electron impact\nC–C cleavage",
            "33–34": "electron impact;C–Br cleavage",
            "35–36": "electron impact;α cleavage",
            "37": "electron impact;−H₂O",
            "38–39": "electron impact;α cleavage",
            "40–41": "electron impact;γ-H transfer\nC–C cleavage",
        },
        "5": {"42": "H₂DO⁺;H₂O"},
        "6": {
            "16–23": "CH₃CO₂⁻;−Cl⁻",
            "29–30": "EtOH;−AcO⁻;AcO⁻",
            "31–32": "NH₃;proton transfer;−EtOH",
            "39–41": "EtNH₂;heat;proton transfer;−H₂O",
            "44–45": "H₃O⁺;H₂O;H₂O, −H⁺;H₃O⁺;H₂O, −H⁺;H₃O⁺, heat;collapse",
            "49–51": "SOCl₂;Cl⁻;−SO₂, −Cl⁻",
        },
        "7–8": {
            "21–23": "(n-Pr)₂CuLi",
            "28": "OH⁻;−CN⁻",
            "32–34": "LiAlH₄;hydride transfer;hydride transfer;H₂O workup",
            "34–35": "DIBAL-H, −78 °C;H₂O workup;−MeOH",
            "42–43": "NH₂OH, mild acid;H⁺;−H₂O;−H⁺",
            "45–47": "NH₂NH₂;−H₂O;KOH, heat;resonance;protonation;OH⁻;−N₂;protonation",
            "47": "Me₂NH, mild acid;H⁺, −H₂O;base",
            "48–49": "Me₂NH;H⁺;−H₂O;NaBH(OAc)₃",
            "49": "pyrrolidine;H⁺;−H₂O|HCHO, H⁺\n−H₂O;ring closure;−H⁺",
            "50–53": "H₃O⁺;H₂O;H₂O, −H⁺",
            "61–64": "HSCH₂CH₂SH, H⁺;H⁺, −H₂O;ring closure\n−H⁺;Raney Ni",
            "74–79": "MeLi;H₃O⁺|(Me)₂CuLi;H₃O⁺",
            "80": "HBr;Br⁻;H⁺, H₂O|OH⁻;−MeO⁻;MeO⁻",
            "83": "HBr;Br⁻;H⁺, H₂O;ethylene glycol, H⁺;H⁺, −H₂O;ring closure\n−H⁺",
        },
        "9": {
            "6–16": "OH⁻;H₂O",
            "17": "H₃O⁺;H₂O|OH⁻;H₂O",
            "18–21": "H₃O⁺;H₂O;Br₂;H₂O",
            "23–25": "OH⁻;resonance;Br₂;OH⁻;Br₂|OH⁻;Br₂;OH⁻;Br₂;OH⁻, Br₂;OH⁻;collapse;proton transfer",
            "28–30": "PBr₃;HBr;Br₂;H₂O;−HBr",
            "38–43": "strong base;EtBr",
            "44–46": "pyrrolidine, H⁺;EtBr;H₂O;H₃O⁺",
            "47": "pyrrolidine, H⁺;CH₃COCl;−Cl⁻;H₃O⁺",
            "49–51": "base;methyl vinyl ketone;protonation",
            "52–53": "Me₂NH, H⁺;methyl vinyl ketone;protonation;H₃O⁺",
            "63–64": "benzaldehyde;H₂O;OH⁻, heat",
        },
        "10": {
            "3–7": "NaOEt;ethyl acetate;−EtO⁻;EtO⁻;H₃O⁺",
            "9–13": "ethyl benzoate;−EtO⁻;EtO⁻;H₃O⁺",
            "11": "NaOEt;ethyl formate;−EtO⁻;EtO⁻;H₃O⁺",
            "14–16": "NaOEt;ring closure;−EtO⁻;EtO⁻;H₃O⁺",
            "21–28": "base;methyl vinyl ketone\nprotonation;base;ring closure\nH₂O;base, heat",
            "30–33": "heat, −CO₂;tautomerization",
            "35–41": "NaOEt;MeBr;1. NaOH, H₂O\n2. H₃O⁺;heat, −CO₂;tautomerization",
            "43–47": "NaOEt;MeBr;1. NaOH, H₂O\n2. H₃O⁺;heat, −CO₂;tautomerization",
        },
        "11": {
            "10–14": "H₃O⁺",
            "15–18": "MeI;base;MeI, base;MeI",
            "19–21": "NaNO₂, HCl\n0–5 °C;proton transfer;H⁺, −H₂O;H₂O, warm",
            "28–29": "aqueous CN⁻;1-bromooctane",
            "32–35": "CN⁻;LiAlH₄;1. hydride\n2. H₂O",
            "43–53": "Br₂;−H⁺",
            "56–62": "HNO₃, H₂SO₄\nstrong heat;−H⁺",
            "63–67": "MeNH₂;base;−Cl⁻",
            "68–69": "NBS, heat\nBr radical;Br₂",
            "70": "NaNO₂, HCl\n0–5 °C;H₂O;proton transfer",
        },
    },
}


# Overall operations omit internal transfers. Keep separate examples distinct.
_overall = {
    "CHMB41": {
        "2": {"10": "OH⁻"},
        "5": {"34–39": "H₃O⁺"},
        "6": {"16": "HBr", "32–36": "1. Hg(OAc)₂, H₂O\n2. NaBH₄", "47–48": "H₂O, fumarase",
              "50–51": "CH₃CO₃H", "56–58": "H₂, metal catalyst"},
        "7": {"16–18": "2 equiv HBr", "20": "2 equiv Br₂", "30–31": "H₂, Lindlar catalyst",
              "32–33": "Na, liquid NH₃"},
        "9": {"118–120": "H₂O|H₂O|MeOH, E1"},
        "10": {"13": "SOCl₂, pyridine", "30–32": "H₂SO₄, heat",
               "33–36": "POCl₃, pyridine", "43–45": "HI", "46–47": "HI|excess HI", "50–52": "H₃O⁺, H₂O"},
    },
    "CHMB42": {
        "1": {"17": "strong base", "34": "Cl₂, FeCl₃", "36–38, 43": "HNO₃, H₂SO₄",
              "39–43": "SO₃, H₂SO₄", "44–50": "1. CH₃COCl, AlCl₃\n2. H₂O"},
        "2": {"43–44": "1. NaNO₂, HCl, 0–5 °C\n2. CuCl", "45–46": "1. phenoxide\n2. H⁺",
              "46": "1. Fe, HCl\n2. NaNO₂, HCl, cold\n3. H₂O, warm"},
        "3": {p: "electron impact" for p in ("8–25", "33–34", "35–36", "37", "38–39", "40–41")},
        "5": {"42": "H₂DO⁺, H₂O"},
        "6": {"16–23": "CH₃CO₂⁻", "29–30": "EtOH", "31–32": "NH₃", "39–41": "EtNH₂, heat",
              "44–45": "H₃O⁺, heat", "49–51": "SOCl₂"},
        "7–8": {
            "21–23": "(n-Pr)₂CuLi", "28": "OH⁻", "32–34": "1. LiAlH₄\n2. H₂O",
            "34–35": "1. DIBAL-H, −78 °C\n2. H₂O", "42–43": "NH₂OH, mild acid",
            "45–47": "NH₂NH₂, KOH, heat", "47": "Me₂NH, mild acid",
            "48–49": "Me₂NH, NaBH(OAc)₃", "49": "pyrrolidine, H⁺|HCHO, mild acid",
            "50–53": "H₃O⁺, H₂O", "61–64": "1. HSCH₂CH₂SH, H⁺\n2. Raney Ni",
            "74–79": "1. MeLi\n2. H₃O⁺|1. Me₂CuLi\n2. H₃O⁺",
            "80": "HBr|OH⁻, H₂O", "83": "1. HBr\n2. ethylene glycol, H⁺",
        },
        "9": {"6–16": "OH⁻, H₂O", "17": "H₃O⁺|OH⁻, H₂O", "18–21": "Br₂, H⁺",
              "23–25": "Br₂, OH⁻ (two cycles)|excess Br₂, OH⁻", "28–30": "1. Br₂, PBr₃\n2. H₂O",
              "38–43": "1. strong base\n2. EtBr", "44–46": "1. pyrrolidine, H⁺\n2. EtBr\n3. H₃O⁺",
              "47": "1. pyrrolidine, H⁺\n2. CH₃COCl\n3. H₃O⁺",
              "49–51": "1. base, methyl vinyl ketone\n2. protonation",
              "52–53": "1. Me₂NH, H⁺\n2. methyl vinyl ketone\n3. H₃O⁺",
              "63–64": "1. benzaldehyde\n2. H₂O, base, heat"},
        "10": {"3–7": "1. NaOEt, ethyl acetate\n2. H₃O⁺", "9–13": "1. ethyl benzoate, EtO⁻\n2. H₃O⁺",
               "11": "1. NaOEt, ethyl formate\n2. H₃O⁺", "14–16": "1. NaOEt\n2. H₃O⁺",
               "21–28": "methyl vinyl ketone\nbase, heat", "30–33": "heat",
               "35–41": "1. NaOEt, then MeBr\n2. NaOH, H₂O\n3. H₃O⁺, heat",
               "43–47": "1. NaOEt, then MeBr\n2. NaOH, H₂O\n3. H₃O⁺, heat"},
        "11": {"10–14": "H₃O⁺", "15–18": "excess MeI, base", "19–21": "1. NaNO₂, HCl, cold\n2. H₂O, warm",
               "28–29": "CN⁻, phase transfer", "32–35": "1. CN⁻\n2. LiAlH₄\n3. H₂O",
               "43–53": "Br₂", "56–62": "HNO₃, H₂SO₄\nstrong heat", "63–67": "MeNH₂, base",
               "68–69": "NBS, heat", "70": "1. NaNO₂, HCl, cold\n2. H₂O"},
    },
}


def _shown_products(inputs, report, number):
    """Include teaching coproducts only when they occur in the selected final state."""
    from rdkit import Chem

    products = report["candidates"].iloc[number-1].products
    extra = {
        "I2/NaOH": "IC(I)I", "aqueous HCl, heat (amide)": "[NH4+]",
        "PPh3 then n-BuLi then aldehyde": "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "EtOH/H+": "O",
    }.get(inputs[1])
    if inputs[1] in {"Grignard", "H2O/H+"}:
        mol = Chem.MolFromSmiles(inputs[0])
        if mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OCC")):
            extra = "CCO"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[CH3]")):
            extra = "CO"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("C1OCCO1")):
            extra = "OCCO"
    if extra is None:
        return products
    extra = Chem.CanonSmiles(extra)
    steps = report["steps"]
    final = steps[steps.path == number].iloc[-1].after
    if extra not in {Chem.CanonSmiles(s) for s in final.split(".")}:
        raise ValueError("Teaching coproduct missing from the selected replay.")
    return products if extra in products else (*products, extra)


def _conditions(inputs):
    """Overall reagents, including the actual second partner and sequential workup."""
    from ._lecture_replay import _comparisons, _worked

    if tuple(inputs) in _comparisons:
        return _comparisons[tuple(inputs)][0][1]
    if tuple(inputs) in _worked:
        return "SOCl₂, pyridine" if inputs[1] == "SOCl₂" else inputs[1]
    _, key, *rest = inputs
    if key in {"Grignard", "NaOMe"}:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(inputs[0])
        if key == "NaOMe" and mol.HasSubstructMatch(Chem.MolFromSmarts("C1CO1")):
            return "1. NaOMe, MeOH\n2. H₂O"
    partner = rest[1] if len(rest) == 2 else ""
    names = {"C[Mg]Br": "MeMgBr", "CC[Mg]Br": "EtMgBr", "Br[Mg]c1ccccc1": "PhMgBr", "CCN": "EtNH₂",
             "CCNC": "EtNHMe", "CCO": "EtOH", "CN": "MeNH₂", "CNC": "Me₂NH"}
    reagent = names.get(partner, partner)
    if key == "Grignard" and mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[#6]")):
        reagent = "2 equiv " + reagent
    labels = {
        "BH3": "1. BH₃\n2. H₂O₂, OH⁻",
        "BH3 then alkaline peroxide (terminal alkyne)": "1. BH₃\n2. H₂O₂, OH⁻",
        "OsO4": "1. OsO₄\n2. aqueous workup",
        "mCPBA then aqueous hydroxide": "1. mCPBA\n2. OH⁻, H₂O",
        "NaNH2 then alkyl halide": "1. NaNH₂\n2. EtBr",
        "2 equiv NaNH2 then H3O+": "1. NaNH₂ (2 equiv)\n2. H₃O⁺",
        "Diels-Alder": "ethylene",
        "alkoxide/OTs": "MeO⁻",
        "Grignard": f"1. {reagent}\n2. H₃O⁺",
        "HCN": "HCN, catalytic CN⁻",
        "LiAlH4": "1. LiAlH₄\n2. H₂O",
        "NaBH4": "1. NaBH₄\n2. protonation",
        "H2O2 then heat": "1. H₂O₂\n2. heat",
        "H2SO4/benzene": "benzene, H₂SO₄",
        "PPh3 then n-BuLi then aldehyde": "1. PPh₃\n2. n-BuLi\n3. EtCHO",
        "acetylide then aqueous workup": "1. MeC≡C⁻\n2. H₂O",
        "acyl chloride + nucleophile": reagent + ", base",
        "alkylamine/SNAr": reagent,
        "amine, heat (lactone)": reagent + ", heat",
        "aqueous HCl, heat (amide)": "HCl, H₂O, heat",
        "enol tautomerization": "H₃O⁺",
        "intramolecular aldol condensation": "base, heat",
        "primary amine/H+": reagent + ", H⁺",
        "secondary amine/H+": reagent + ", H⁺",
        "quaternary ammonium hydroxide, heat": "OH⁻, heat",
        "self-aldol addition": "2 equiv substrate\nOH⁻, H₂O",
        "self-aldol condensation": "2 equiv substrate\nOH⁻, H₂O, heat",
        "HBr (thermodynamic)": "HBr, heat",
    }
    if key in labels:
        return labels[key]
    return ", ".join(filter(None, (key.replace("/", ", "), *rest))).translate(
        str.maketrans("234+", "₂₃₄⁺"))
