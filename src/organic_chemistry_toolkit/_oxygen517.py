"""Carboxylate trapping under mild base and cyclic bromide displacement."""

_ALLYL = "carboxylate ester formation with allyl bromide"
_BENZYL = "benzyl bromide esterification of a hydroxy or indole acid"
_RELEASE = "reductive deallylation of an allyl carboxylate ester"
_CYCLIC = "phenoxide displacement of a cyclic secondary bromide"
_STEPS = (_ALLYL, _BENZYL, _RELEASE, _CYCLIC)


def _families():
    acid = "[C;X3;+0;$(C-[#6]):1](=[O;D1;+0:2])-!@"
    # Unsubstituted, unlabelled allyl termini give the same constitution
    # on direct and transposed attack. Do not claim isotope selectivity.
    allyl = "[0CH2:4]-[CH:6]=[0CH2:7]"
    benzyl = "[CH2;$(C-c1ccccc1):4]"
    for name, arm, feed, partner, goal in (
        (_ALLYL, allyl, "CC(=O)O", "C=CCBr", "CC(=O)OCC=C"),
        (_BENZYL, benzyl, "OCCC(=O)O", "BrCc1ccccc1", "OCCC(=O)OCc1ccccc1"),
    ):
        def with_spectator(pattern):
            if name == _ALLYL:
                return pattern
            return "(" + pattern + ".[$([OH]-[CX4]),$([nH]1ccc2ccccc21):8])"

        def retain(pattern):
            return pattern if name == _ALLYL else "(" + pattern + ".[*:8])"

        transferred = "[CH2:4]" if name == _BENZYL else "[CH2:4]-[CH:6]=[CH2:7]"
        yield (
            name,
            with_spectator(acid + "[OH;D1;+0:3]") + ".[Br:5]-" + arm +
            ">>" + retain("[C:1](=[O:2])-[OH0:3]-" + transferred) + ".[BrH:5]",
            with_spectator(acid + "[O;D2;+0:3]-!@" + arm) +
            ">>" + retain("[C:1](=[O:2])-[OH:3]") + ".Br-" + transferred,
            "Preform the mono-carboxylate with bicarbonate, then add limiting "
            "bromide under mild conditions. Compare lactonization and competing "
            "alcohol or heterocycle alkylation. The acid OH mapping represents "
            "one carboxylate path, not isotope preference. HBr is formal.",
            (feed, partner), (goal, "Br"),
        )
    yield (
        _RELEASE, acid + "[O;D2;+0:3]-!@" + allyl +
        ">>[C:1](=[O:2])-[OH:3].[CH3:4]-[CH:6]=[CH2:7]",
        None,
        "Pd(0) and a hydride donor such as phenylsilane, then acid workup. "
        "Model reductive capture of the allyl fragment as propene. Check catalyst "
        "coordination, reduction of other groups and competing allyl transfer.",
        ("C=CCOC(=O)CCC(=O)OC",), ("O=C(O)CCC(=O)OC", "C=CC"),
    )
    site = ";R1;r5,r6,r7;+0;$(C(@[CH2;R1])@[CH2;R1]):1]"
    yield (
        _CYCLIC,
        "[C@H" + site + "-[Br:2].[OH;D1;+0:3]-[c:4]"
        ">>[C@@H:1]-[OH0:3]-[c:4].[BrH:2]",
        "[C@@H" + site + "-!@[O;D2;+0:3]-[c:4]>>[C@H:1]Br.[OH:3]-[c:4]",
        "Phenoxide under polar aprotic conditions. Backside displacement inverts "
        "the attacked center. Check E2, especially trans-diaxial elimination, "
        "and ring accessibility. HBr is formal. No substitution preference.",
        ("BrC1CCCC1", "Oc1ccccc1"), ("c1ccc(OC2CCCC2)cc1", "Br"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "epoxide": "[O;r3]",
        "reactive sulfur": "[SX2,SH]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "aldehyde": "[CH]=O", "anhydride": "C(=O)OC(=O)",
        "additional halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]",
        "tethered halide": "[OH].[CX4][Br,Cl,I]", "sulfonate": "[CX4]OS(=O)=O",
    }
    capture = {
        **common, "multiple acids": "C(=O)[OH].C(=O)[OH]", "phenol": "c[OH]",
        "active methylene": "C(=O)[CH,CH2]C(=O)", "extra alcohol": "[OH].[OH].[OH]",
        "other nucleophile": "[N,SH,nH;!$([nH]1ccc2ccccc21)]",
        "heterocycle on bromide": "[n].[CX4]Br",
        "other azine": "[nH0;!$(n1cnccc1);!$(n1cccnc1)]",
    }
    return {
        _ALLYL: capture,
        _BENZYL: {**capture, "multiple spectators": "[nH].[OH].[OH]"},
        _RELEASE: {**common, "another alkene": "C=C.C=C", "alkyne": "C#C",
                   "other reactive halide": "[$([CX4][Cl,Br,I]),$(c[Br,I])]",
                   "free amine": "[NH,NH2;!$(NC=O)]", "ketone": "[#6]C(=O)[#6]"},
        _CYCLIC: {**common, "other OH": "[OH].[OH]", "nitrogen": "[#7]",
                  "alkene": "C=C", "carbonyl": "C=O"},
    }
