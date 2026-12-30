"""Explicit formyl and halogen donors; no stereospecific benzylic ionization claim."""

from rdkit import Chem

_FORMYL = tuple(f"aryl {x} metal exchange and formylation with DMF" for x in ("bromide", "iodide"))
_APPEL = "primary alcohol Appel bromination with carbon tetrabromide"
_CHLORIDE = "secondary benzylic alcohol chlorination with thionyl chloride"
_CAPTURE = tuple(f"secondary benzylic {x} substitution with piperazine" for x in ("chloride", "bromide"))
_STEPS = (*_FORMYL, _APPEL, _CHLORIDE, *_CAPTURE)
_SITE = "[CH;R0;+0;$(C(-c1ccccc1)-[CX4;H2,H3]):1]"
_REACTIVE_CENTER = Chem.MolFromSmarts(_SITE.replace(":1]", ";$(C-[OH,Cl,Br]):1]"))


def _families():
    for name, x in zip(_FORMYL, ("Br", "I")):
        aryl = "[c;R1;+0;$(c1ccccc1):1]"
        yield (
            name, aryl + f"-{x}.[CH:3](=[O:4])-[N:5]([CH3:6])[CH3:7]"
            ">>[c:1]-[CH:3]=[O:4].[NH:5]([CH3:6])[CH3:7]",
            aryl + "-[CH:3]=[O:4]>>[c:1]" + x + ".[CH:3](=[O:4])N(C)C",
            "Exchange halogen for magnesium with i-PrMgCl/LiCl in dry THF before adding DMF. Hydrolyze the "
            "addition intermediate, then neutralize. The aldehyde carbon comes from DMF. "
            "Oxygen retention is formal; exchange on workup is not predicted. "
            "Dimethylamine is drawn neutral; metal salts and the exchange "
             "byproduct are omitted. Check competing metalation, tertiary amine "
             "coordination, alkene or vinyl chloride reactivity and coupling.",
            (x + "c1ccc(C)cc1", "CN(C)C=O"), ("Cc1ccc(C=O)cc1", "CNC"),
        )
    primary = "[CH2;D2;+0;$(C-[#6]);!$(C-[CX4;H0]);!$(C-C=C):1]"
    yield (
        _APPEL, primary + "-[OH:2].[Br:3][C:4]([Br:5])([Br:6])[Br:7]"
        ">>[CH2:1]-[Br:3].[CH:4]([Br:5])([Br:6])[Br:7]."
        "[OH0:2]=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        primary + "-[Br:3]>>[CH2:1]O.[Br:3]C(Br)(Br)Br",
        "PPh3 and carbon tetrabromide under dry conditions. The alcohol oxygen goes "
        "to triphenylphosphine oxide; the donor carbon leaves in bromoform. "
        "Check elimination and substitution at other electrophilic sites. Compare "
        "benzofuran bromination, azole quaternization, amide activation and Boc loss.",
        ("CCCO", "BrC(Br)(Br)Br"), ("CCCBr", "BrC(Br)Br", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
    )
    yield (
        _CHLORIDE, _SITE + "-[OH:2].[Cl:3][S;D3:4](=[O:5])[Cl:6]"
        ">>[CH:1]-[Cl:3].[OH0:2]=[S:4]=[O:5].[ClH:6]",
        _SITE + "-[Cl:3]>>[CH:1]O.[Cl:3]S(=O)Cl",
        "Dry thionyl chloride, then remove excess reagent. Ionization and elimination "
        "can compete. No stereochemical prediction at the benzylic carbon.",
        ("CC(O)c1ccccc1", "O=S(Cl)Cl"), ("CC(Cl)c1ccccc1", "O=S=O", "Cl"),
    )
    ring = "1[CH2:4][CH2:5][NH:6][CH2:7][CH2:8]1"
    for name, x in zip(_CAPTURE, ("Cl", "Br")):
        yield (
            name, _SITE + f"-[{x}:2].[NH:3]" + ring + ">>[CH:1]-[NH0:3]" + ring + f".[{x}H:2]",
            _SITE + "-[NH0:3]" + ring + ">>[CH:1]" + x + ".[NH:3]" + ring,
            "Add limiting benzylic halide to excess free piperazine. HX denotes acid "
            "captured by base. Check elimination, ionization and bis-alkylation. "
            "No configuration assigned at the benzylic carbon.",
            ("CC(" + x + ")c1ccccc1", "N1CCNCC1"), ("CC(c1ccccc1)N1CCNCC1", x),
        )


def _restrictions():
    common = {"charged site": "[!+0]", "sensitive site": "[P,n,o,s,$(O-O),$([O;r3])]",
              "other sulfur": "[S;!$(S(=O)(Cl)Cl)]",
              "carbonyl or nitrile": "[$(C=O),$(C#N)]", "unsaturation": "C=,#C"}
    benzylic = {**common, "second alcohol": "[OH].[OH]", "amine on arene": "c.N",
                "additional alkyl halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]"}
    return {
        **{name: {"additional halide": "[Br,I].[Br,I]", "protic site": "[OH,NH,NH2,nH,SH]",
                  "electrophile": "[$(C#N),$([O;r3]),$(O-O)]",
                  "other carbonyl": "[C;!$([CH](=O)N)]=O", "formamide on arene": "c.[CH](=O)N",
                  "other nitrogen": "[N;!$(N([CX4,c])([CX4,c])[CX4,c]);!$(N[CH]=O)]",
                  "incompatible group": "[!+0,S,P,n,o,s,$([CX4]-[Cl,Br,I]),$(C#C)]",
                  "conjugated or heteroatom-substituted alkene": "C=C-[c,CX3,N,O,S]"}
           for name in _FORMYL},
        _APPEL: {**common, "additional alcohol": "[OH].[OH]",
                 "sensitive site": "[P,s,$(O-O),$([O;r3])]",
                 "other oxygen heterocycle": "[o;!$(o1ccc2ccccc21)]",
                 "other azole or azine": "[n;!$(n1cn(-[CX4])c2ccccc21);!$(n1(-[CX4])cnc2ccccc21)]",
                 **{f"nearby nitrogen ({n} carbons)": "[n,N]" + "[CX4]" * n + "[OH]"
                    for n in range(1, 5)},
                 "amine": "[N;!$([NH](-[CX4])-C(=O)-[#6]);!$(N([CX4])([CX4])C(=O)O[CX4])]",
                 **{f"short hydroxy amide ({n} carbons)": "NC(=O)" + "[CX4]" * n + "[OH]"
                    for n in range(1, 4)},
                 "carbonyl or nitrile": "[$([C;!$(C(=O)([CH3])O[CX4]);"
                                         "!$(C(=O)([NH])[#6]);!$(C(=O)([NH0])O[CX4])]=O),$(C#N)]",
                 "activated ester": "C(=O)OC=O",
                 "alkyl halide on substrate": "[OH].[CX4][Cl,Br,I]"},
        _CHLORIDE: {**benzylic, "alkyl halide": "[CX4][Cl,Br,I]"},
        **{name: {**benzylic, "alcohol": "[OH]"} for name in _CAPTURE},
    }
