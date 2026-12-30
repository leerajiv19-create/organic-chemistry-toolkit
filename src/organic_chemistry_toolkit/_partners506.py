"""Terminal alkyne transfer and hydroxylamine cyclocondensation."""

_TRIFLATE = "Sonogashira coupling with an aryl triflate"
_ISOXAZOLE = "isoxazole from a 1,3-diketone and hydroxylamine"
_BRANCHED = "4-substituted isoxazole from a 1,3-diketone and hydroxylamine"
_OPEN = "terminal epoxide opening with a secondary dialkylamine"
_STEPS = (_TRIFLATE, _ISOXAZOLE, _BRANCHED, _OPEN)


def _families():
    yield (
        _OPEN,
        "[O;D2;+0:1]1[CH2:2][CH;$(C-[#6]):3]1.[NH;D2;+0;$(N([CX4])[CX4]):4]"
        ">>[OH:1][CH:3][CH2:2][NH0:4]",
        "[OH;D1:1][CH;$(C-[#6]):3][CH2:2]-!@[NH0;D3;+0;$(N([CX4])([CX4])[CX4]):4]"
        ">>[OH0:1]1[CH2:2][CH:3]1.[NH:4]",
        "Add the terminal epoxide to free dialkylamine without acid activation. "
        "Model backside attack at CH2 and proton transfer to the alkoxide. "
        "Retain the substituted carbon's C–O bond. Check internal attack, "
        "ester aminolysis and polymerization; no site preference is assigned.",
        ("CC1CO1", "CNC"), ("CC(O)CN(C)C",),
    )
    aryl = "[c;$(c1ccccc1):1]"
    tail = "[S;D4;+0:3](=[O:4])(=[O:5])-[C;$(C(F)(F)F):6]"
    alkyne = "#[C;D2;+0;$(C-[#6]):8]"
    yield (
        _TRIFLATE,
        aryl + "-[O;D2;+0:2]-" + tail + ".[CH;D1;+0:7]" + alkyne
        + ">>[c:1]-[CH0:7]#[C:8].[OH:2]-" + tail,
        aryl + "-!@[C;D2:7]" + alkyne + ">>[c:1]OS(=O)(=O)C(F)(F)F.[CH:7]#[C:8]",
        "Pd catalyst with a supporting phosphine and amine base under inert gas. "
        "Use dry conditions and check triflate hydrolysis and alkyne homocoupling. "
        "Triflic acid denotes the acid equivalent captured by base.",
        ("FC(F)(F)S(=O)(=O)Oc1ccccc1", "C#CCO"), ("OCC#Cc1ccccc1", "O=S(=O)(O)C(F)(F)F"),
    )
    # Both matches of an unsymmetrical diketone are intentional. N enters
    # at C3, and the N–O bond of hydroxylamine survives ring formation.
    keto = "[C;D3;+0;$(C(-[#6])-[#6]):{}]"
    ring = "[c;R1;D3;$(c-!@[#6]):{}]"
    for name, h, branch in ((_ISOXAZOLE, 2, ""), (_BRANCHED, 1, "(C)")):
        yield (
            name,
            keto.format(3) + f"(=[O:6])-!@[C;X4;H{h};!$(C-[!#6]):4]-!@" + keto.format(5)
            + "(=[O:7]).[NH2;D1;+0:2]-[OH;D1;+0:1]"
            f">>[oH0:1]1[nH0:2][c:3][cH{h-1}:4][c:5]1.[OH2:6].[OH2:7]",
            "[o;D2:1]1[n;D2:2]" + ring.format(3) + f"[c;R1;H{h-1};!$(c-[!#6]):4]" + ring.format(5)
            + f"1>>[C:3](=O)-[CH{h}:4]-[C:5]=O.[NH2:2]-[OH:1]",
            "Warm with free hydroxylamine in buffered aqueous ethanol. Compare oxime "
            "formation at either ketone, then O cyclization and dehydration. Both "
            "carbonyl oxygens leave in water. Check ester aminolysis and incomplete closure.",
            (f"CC(=O)C{branch}C(C)=O", "NO"), (f"Cc1c{branch}c(C)on1", "O", "O"),
        )


def _restrictions():
    common = {
        "charged partner": "[!+0]", "explicit hydrogen": "[#1]",
        "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,I]",
        "epoxide": "[O;r3]", "free thiol": "[SH]", "alkyl halide": "[CX4][Cl,Br,I]",
    }
    return {
        _OPEN: {**{k: v for k, v in common.items() if k != "epoxide"},
                "additional epoxide": "[O;r3].[O;r3]", "amino epoxide": "[O;r3].[NH,NH2]",
                "additional NH": "[NH,NH2].[NH,NH2]", "free acid": "C(=O)[OH]",
                "aldehyde or ketone": "[C;!$(C-[!#6])]=O", "Michael acceptor": "C=CC=O",
                "anhydride": "C(=O)OC(=O)", "sulfonate": "[CX4]OS(=O)=O"},
        _TRIFLATE: {**common, "competing aryl halide": "c[Br,I,Cl]",
                    "multiple triflates": "OS(=O)(=O)C(F)(F)F.OS(=O)(=O)C(F)(F)F",
                    "multiple terminal alkynes": "[CH]#C.C#[CH]",
                    "internal capture": "OS(=O)(=O)C(F)(F)F.C#[CH]",
                    "free NH": "[NH,NH2,nH]", "free acid": "C(=O)[OH]"},
        **{name: {**common, "other ketone or aldehyde": "[C;!$(C-[!#6])]=O."
                      "[C;!$(C-[!#6])]=O.[C;!$(C-[!#6])]=O",
                      "aldehyde": "[CH]=O", "nitrile": "C#N", "activated alkene": "C=CC=O",
                      "competing ester": "C(=O)CC(=O)O", "anhydride": "C(=O)OC(=O)",
                      "additional hydroxylamine": "C=O.NO"} for name in (_ISOXAZOLE, _BRANCHED)},
    }
