"""Ring closures and competing capture with explicit structural partners."""

_ACID = "benzothiazole cyclodehydration with a carboxylic acid"
_ALDEHYDE = "benzothiazoline condensation with an aldehyde"
_OXIDIZE = "oxidative aromatization of a 2-substituted benzothiazoline"
_ARYL_THIOUREA = "oxidative ortho cyclization of an arylthiourea to a 2-aminobenzothiazole"
_OXAZOLINE = "oxazoline cyclodehydration of a beta-hydroxyamide"
_THIOL = "oxadiazole thiol formation from a hydrazide and carbon disulfide"
_THIONE = "oxadiazole thione formation from a hydrazide and carbon disulfide"
_DIAMINE = "chloroazine substitution with ethylenediamine"
_STEPS = (_ACID, _ALDEHYDE, _OXIDIZE, _OXAZOLINE, _THIOL, _THIONE, _DIAMINE, _ARYL_THIOUREA)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    # The thiol sulfur and the amino nitrogen remain bonded to the same
    # aromatic carbons. The aldehyde branch retains its C-H until oxidation.
    partner = "[NH2;D1;+0:4]-[c;R1;$(c1ccccc1):5]:[c;R1:6]-[SH;D1;+0:7]"
    opened = "[NH2:4]-[c:5]:[c:6]-[SH:7]"
    edge = "[c;R2;$(c1ccccc1):5]:[c;R2:6]"
    aromatic = "[c;R1;D3;$(c-!@[#6]):1]1:[nH0;D2;+0:4]:" + edge + ":[s;D2;+0:7]:1"
    reduced = "[CH;R1;D3;$(C-!@[#6]):1]1-[NH;D2;+0:4]-" + edge + "-[S;D2;+0:7]-1"
    arom = "[cH0:1]1:[nH0:4]:[c:5]:[c:6]:[s:7]:1"
    yield (
        _ARYL_THIOUREA,
        "[NH2;D1:2]-[C;D3:1](=[S;D1:7])-[NH;D2:4]-[c;R1;$(c1ccccc1):5]:[cH;R1:6]"
        ">>[NH2:2]-[c:1]1:[nH0:4]:[c:5]:[cH0:6]:[s:7]:1",
        "[NH2;D1:2]-[c;R1:1]1:[n;D2:4]:" + edge + ":[s;D2:7]:1"
        ">>[NH2:2]-[C:1](=[S:7])-[NH:4]-[c:5]:[cH:6]",
        "Oxidative cyclization with bromine in acetic acid, then neutralize. The thiourea "
        "sulfur bonds to an ortho carbon bearing H. Two HBr equivalents are omitted. "
        "Compare both ortho sites; check competing bromination and sulfur oxidation.",
        ("NC(=S)Nc1ccccc1",), ("Nc1nc2ccccc2s1",),
    )
    saturated = "[CH:1]1-[NH:4]-[c:5]:[c:6]-[S:7]-1"
    yield (
        _ACID, "[C;D3;$(C-[#6]):1](=[O:2])-[OH:3]." + partner + ">>" + arom + ".[OH2:2].[OH2:3]",
        aromatic + ">>[C:1](=O)O." + opened,
        "Dehydrating acid and heat, then neutral workup. Net acylation and ring closure; "
        "two formal waters. Check thiol oxidation and acid-sensitive substituents.",
        ("CCC(=O)O", "Nc1ccccc1S"), ("CCc1nc2ccccc2s1", "O", "O"),
    )
    yield (
        _ALDEHYDE, "[CH;D2;$(C-[#6]):1]=[O:2]." + partner + ">>" + saturated + ".[OH2:2]",
        reduced + ">>[CH:1]=O." + opened,
        "Condense the aldehyde with ortho-aminothiophenol under oxygen exclusion. "
        "Net imine formation and thiol addition. Either face is possible. Air may oxidize "
        "the cyclic intermediate; aromatization is a separate operation.",
        ("CCC=O", "Nc1ccccc1S"), ("CCC1Nc2ccccc2S1", "O"),
    )
    yield (
        _OXIDIZE, reduced + ">>" + arom, aromatic + ">>" + saturated,
        "Oxidative aromatization with activated MnO2, then filtration. Net removal of "
        "C2-H and N-H; reduced oxidant omitted. Check sulfur oxidation.",
        ("CCC1Nc2ccccc2S1",), ("CCc1nc2ccccc2s1",),
    )
    # Retention model: activate the amide carbonyl, not the alcohol carbon.
    yield (
        _OXAZOLINE,
        "[C;R0;$(C-[#6]):1](=[O:2])-[NH:3]-[CX4;R0;!$(C-[!#6;!#7]);!$(C(N)N):4]-[CH2:5]-[OH:6]"
        ">>[C:1]1=[NH0:3]-[C:4]-[CH2:5]-[OH0:6]-1.[OH2:2]",
        "[C;R1;$(C-[#6]):1]1=[NH0;D2:3]-[CX4;R1:4]-[CH2:5]-[O;D2:6]-1"
        ">>[C:1](=O)-[NH:3]-[C:4]-[CH2:5]-[OH:6]",
        "Cyclodehydrate a preformed hydroxyamide by amide activation, then neutralize. "
        "Formal water loss assumes capture by the terminal alcohol. Other activation "
        "methods can change oxygen provenance. Check competing dehydration.",
        ("CC(=O)NCCO",), ("CC1=NCCO1", "O"),
    )
    for name, ring, target in (
        (_THIOL, "[nH0:4]:[c:5](-[SH:6])", "CCc1nnc(S)o1"),
        (_THIONE, "[nH:4]:[c:5](=[S:6])", "CCc1n[nH]c(=S)o1"),
    ):
        yield (
            name, "[C;R0;$(C-[#6]):1](=[O:2])-[NH:3]-[NH2:4].[S;D1:6]=[C:5]=[S;D1:7]"
            ">>[c:1]1:[n:3]:" + ring + ":[o:2]:1.[SH2:7]",
            "[c;R1;$(c-[#6]):1]1:[n;D2:3]:" + ring + ":[o;D2:2]:1"
            ">>[C:1](=[O:2])-[NH:3]-[NH2:4].[S:6]=[C:5]=S",
            "Carbon disulfide and base, heat then acidify. The hydrazide oxygen closes "
            "onto the dithiocarbazate carbon. H2S represents formal sulfide release after "
            "workup. Thiol and thione are tautomers; no preference assigned. "
            "With a diarylamine, assume selective hydrazide capture and check "
            "for dithiocarbamate formation at the less nucleophilic diarylamine.",
            ("CCC(=O)NN", "S=C=S"), (target, "S"),
        )
    ipso = _activated_ipso(*_AZINE_SITES)
    yield (
        _DIAMINE, ipso + "-[Cl:2].[NH2:3]-[CH2:4]-[CH2:5]-[NH2:6]"
        ">>[c:1]-[NH:3]-[CH2:4]-[CH2:5]-[NH2:6].[ClH:2]",
        ipso + "-!@[NH:3]-[CH2:4]-[CH2:5]-[NH2:6]>>[c:1]Cl.[NH2:3]-[CH2:4]-[CH2:5]-[NH2:6]",
        "Limiting activated chloroazine and excess free ethylenediamine. HCl denotes "
        "acid captured by base. Check double substitution and further arylation.",
        ("Clc1ccccn1", "NCCN"), ("NCCNc1ccccn1", "Cl"),
    )


def _restrictions():
    common = {"charged species": "[!+0]", "alkyl halide": "[CX4][Cl,Br,I]",
              "acyl halide": "C(=O)[Cl,Br]", "epoxide": "[O;r3]", "peroxide": "OO"}
    single = {**common, "multiple carbonyls": "C=O.C=O", "other thiol": "[SH].[SH]",
              "multiple free amines": "[NH,NH2;!$(NC=O)].[NH,NH2;!$(NC=O)]"}
    # Keep the two hydrazide nitrogens. A single diarylamine can be a
    # spectator under mild base; do not extend this to aniline or alkylamines.
    other_n = "[N;!$([NH;D2](-c)-c)]"
    hydrazide = {**common, "multiple carbonyls": "C=O.C=O",
                 "other nucleophile": "[SH,OH,nH]", "activated alkene": "C=C-C=O",
                 "extra nitrogen": ".".join([other_n] * 3),
                 "multiple additional nitrogens": "N.N.N.N"}
    return {
        _ARYL_THIOUREA: {**common, "other NH": "[NH,NH2].[NH,NH2].[NH,NH2]",
                         "other sulfur": "[#16].[#16]", "competing oxidation": "[nH,OH,SH,o]",
                         "alkene or alkyne": "C=,#C", "aldehyde": "[CH]=O",
                         "acid-sensitive group": "[$(C(O)O),$(OC(C)(C)C),$(O[Si])]",
                         "isotopic H": "[#1;!0*]"},
        _ACID: {**single, "acid-sensitive group": "[$(C(O)O),$(OC(C)(C)C)]",
                "thiol on acid partner": "[SH].C(=O)O",
                "free alcohol": "[OH]-[CX4]", "amino acid": "[NH,NH2].C(=O)O"},
        _ALDEHYDE: {**single, "conjugated enal": "C=C-C=O", "amino aldehyde": "[NH,NH2].[CH]=O",
                    "carbonyl on thiol": "[SH].C=O"},
        _OXIDIZE: {**common, "oxidizable alcohol": "[OH][CX4][c,CX3]",
                   "other thiol": "[SH]", "additional sulfide": "[SX2].[SX2]"},
        _OXAZOLINE: {**single, "additional OH": "[OH].[OH]", "other NH": "[NH].[NH,NH2,nH]",
                     "thiol": "[SH]"},
        **{k: hydrazide.copy() for k in (_THIOL, _THIONE)},
        _DIAMINE: {**common, "competing ring halide": "cCl.c[F,Cl,Br,I]",
                   "carbonyl trap": "C=O", "sulfonyl chloride": "S(=O)(=O)Cl"},
    }
