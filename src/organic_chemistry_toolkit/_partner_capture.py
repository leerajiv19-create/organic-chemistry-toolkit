"""Net additions and acyl transfers requiring explicit stock partners."""

_ALKYL = "$(N-[CX4])"
_ARYL = "$(N-c)"
_DIALKYL = "$(N(-[CX4])-[CX4])"
_ACYL = "$(N-C(=O)-[#6])"

# Separate connectivity classes keep the older, more restrictive templates
# for aryl/alkyl ureas and secondary amine + alkyl isocyanate intact.
_CAPTURES = {
    "dialkyl urea formation": (_ALKYL, _ALKYL, "O"),
    "diaryl urea formation": (_ARYL, _ARYL, "O"),
    "secondary aliphatic amine addition to aryl isocyanate": (_DIALKYL, _ARYL, "O"),
    "dialkyl thiourea formation": (_ALKYL, _ALKYL, "S"),
    "diaryl thiourea formation": (_ARYL, _ARYL, "S"),
    "aryl amine addition to alkyl isothiocyanate": (_ARYL, _ALKYL, "S"),
    "secondary aliphatic amine addition to isothiocyanate": (_DIALKYL, "$(N-[CX4,c])", "S"),
    "primary amine addition to acyl isothiocyanate": ("$(N-[CX4,c])", _ACYL, "S"),
}
_ACTIVE = "4-nitrophenyl ester aminolysis"
_PHOSPHONATE = "methyl ester acylation with dimethyl methylphosphonate"
_LACTAM = "secondary amine capture of alkyl isocyanate alongside a lactam"
_STEPS = (*_CAPTURES, _LACTAM, _ACTIVE, _PHOSPHONATE)


def _families():
    for name, (amine, donor, atom) in _CAPTURES.items():
        secondary = amine == _DIALKYL
        free, bound = ("NH;D2", "NH0;D3") if secondary else ("NH2;D1", "NH;D2")
        reactant = f"[{free};+0;{amine}:1].[N;X2;+0;{donor}:2]=[C;X2;+0:3]=[{atom};D1;+0:4]"
        product = f"[{bound};+0;{amine}:1]-!@[C;X3;+0:3](=[{atom};D1;+0:4])-!@[NH;D2;+0;{donor}:2]"
        group = "c1ccccc1" if donor == _ARYL else "C(=O)C" if donor == _ACYL else "CC"
        arm = "c1ccccc1" if amine == _ARYL else "C"
        n = "N(C)" if secondary else "N"
        yield (
            name,
            reactant + f">>[{'NH0' if secondary else 'NH'}:1]-[C:3](=[{atom}:4])-[NH:2]",
            product + f">>[{'NH' if secondary else 'NH2'}:1].[NH0:2]=[C:3]=[{atom}:4]",
            "Use the neutral free amine under dry conditions. Attack at the central carbon "
            "of N=C=" + atom + " and net proton transfer to donor nitrogen. Check water, "
            "competing nucleophiles and further addition." +
            (" Acyl substitution may compete with thiourea formation." if donor == _ACYL else ""),
            (arm + n, atom + "=C=N" + group), (arm + n + "C(=" + atom + ")N" + group,),
        )

    # An isolated lactam N-H is not a second free dialkylamine. Require
    # both sites on the same reactant, and do not deprotonate the lactam.
    lactam = "[NH;D2;+0;R:5]@[C;D3;+0:6](=[O:7])@[#6:8]"
    yield (
        _LACTAM,
        f"([NH;D2;+0;{_DIALKYL}:1].{lactam}).[N;X2;+0;{_ALKYL}:2]=[C;X2;+0:3]=[O;D1;+0:4]"
        ">>([NH0:1]-[C:3](=[O:4])-[NH:2].[NH:5]-[C:6](=[O:7])-[#6:8])",
        f"([NH0;D3;+0;{_DIALKYL}:1]-!@[C;X3;+0:3](=[O:4])-!@[NH;D2;+0;{_ALKYL}:2].{lactam})"
        ">>([NH:1].[NH:5]-[C:6](=[O:7])-[#6:8]).[NH0:2]=[C:3]=[O:4]",
        "Use one equivalent of alkyl isocyanate with the free secondary amine under dry, "
        "neutral conditions. Avoid strong base; check competing lactam N functionalization.",
        ("O=C1CNCCN1", "CCN=C=O"), ("CCNC(=O)N1CCNC(=O)C1",),
    )
    acyl = "[C;D3;+0;$(C-[#6]):1](=[O;D1;+0:2])"
    phenyl = "c1[cH][cH]c([N+](=O)[O-])[cH][cH]1"
    yield (
        _ACTIVE,
        acyl + f"-[O;D2;+0;$(O-{phenyl}):3].[NH2;D1;+0;$(N-[c,CX4]):4]"
        ">>[C:1](=[O:2])-[NH:4].[OH:3]",
        acyl + "-!@[NH;D2;+0;$(N-[c,CX4]):4]>>[C:1](=[O:2])Oc1ccc([N+](=O)[O-])cc1.[NH2:4]",
        "Add the free primary amine to the 4-nitrophenyl ester under dry conditions. "
        "Acyl substitution releases 4-nitrophenol after proton transfer. Check hydrolysis.",
        ("CC(=O)Oc1ccc([N+](=O)[O-])cc1", "CCN"), ("CCNC(C)=O", "O=[N+]([O-])c1ccc(O)cc1"),
    )
    phosphorus = "[P;D4;+0;$(P(=O)(O[CH3])(O[CH3])):5]"
    yield (
        _PHOSPHONATE,
        acyl + "-[O;D2;+0:3]-[CH3;D1:4].[CH3;D1:6]-" + phosphorus +
        ">>[C:1](=[O:2])-[CH2:6]-[P:5].[OH:3]-[CH3:4]",
        acyl + "-!@[CH2;D2:6]-" + phosphorus + ">>[C:1](=[O:2])OC.[CH3:6]-[P:5]",
        "Preform the phosphonate carbanion with strong base in cold dry THF. Add the methyl "
        "ester, then quench. Methanol is shown after workup. Check enolization and overacylation.",
        ("COC(=O)c1ccccc1", "COP(C)(=O)OC"), ("COP(=O)(CC(=O)c1ccccc1)OC", "CO"),
    )


def _restrictions():
    common = {
        "protic competitor": "[OH,SH,nH]", "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide or aziridine": "[O,N;r3]", "acyl halide": "C(=O)[F,Cl,Br,I]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]", "anhydride": "C(=O)OC(=O)",
        "aldehyde or ketone": "[$([CH,CH2]=O),$([#6]C(=O)[#6])]",
        "Michael acceptor": "C=C-C=O", "multiple NH sites": "[NH,NH2].[NH,NH2]",
    }
    capture = {
        **common, "charged species": "[!+0]", "amino donor": "[NH,NH2].N=C=[O,S]",
        "multiple donors": "N=C=[O,S].N=C=[O,S]", "activated ester": "C(=O)Oc",
    }
    # A single carbamate NH on the amine feed is not a second free
    # nucleophile. Keep the donor-side amino veto and reject diamines.
    acyl_capture = {k: v for k, v in capture.items() if k != "multiple NH sites"}
    acyl_capture.update({
        "competing nitrogen": "[NH,NH2;!$([NH]-C(=O)O[CX4])].[NH,NH2;!$([NH]-C(=O)O[CX4])]",
        "multiple carbamates": "[NH]C(=O)O.[NH]C(=O)O",
    })
    return {
        **{name: capture.copy() for name in _CAPTURES},
        "primary amine addition to acyl isothiocyanate": acyl_capture,
        _LACTAM: {
            **{k: v for k, v in capture.items() if k != "multiple NH sites"},
            "additional NH": "[NH].[NH].[NH]", "primary amine": "[NH2]",
            "imide": "C(=O)NC=O", "sulfonamide": "S(=O)(=O)N",
        },
        _ACTIVE: {
            **common, "charge outside nitro group": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
            "amino ester donor": "[NH,NH2].C(=O)Oc", "multiple aryl esters": "C(=O)Oc.C(=O)Oc",
            "heterocumulene": "N=C=[O,S]",
        },
        _PHOSPHONATE: {
            **common, "charged species": "[!+0]", "NH": "[NH,NH2]",
            "additional carbonyl": "C=O.C=O", "other electrophile": "[N,n,S,B,Si]",
            "exchange or deprotonation": "[$([Br,I]),$([CH]#C)]",
            "enolizable alpha methine": "[CH;X4]-C(=O)O", "additional phosphorus": "P.P",
        },
    }
