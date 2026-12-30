"""Staged carbonyl transfer from explicit phenyl chloroformate via RNHCOOPh."""

_CAPTURE = "primary amine capture of phenyl chloroformate"
_PRIMARY = "O-phenyl carbamate aminolysis with a primary amine"
_SECONDARY = "O-phenyl carbamate aminolysis with a secondary amine"
_STEPS = (_CAPTURE, _PRIMARY, _SECONDARY)


def _families():
    primary = "$(N-[CX4,c])"
    secondary = "$(N(-[CX4,c])-[CX4,c])"
    free = f"[NH2;X3;+0;{primary}:1]"
    bound = f"[NH;X3;+0;{primary}:1]"
    carbonyl = "[C;D3;+0:2](=[O;D1;+0:3])"
    phenoxy = "[O;D2;+0;$(O-c1[cH][cH][cH][cH][cH]1):4]"
    donor = bound + "-!@" + carbonyl + "-" + phenoxy
    example = "O=C(Nc1ccccc1)Oc1ccccc1"
    yield (
        _CAPTURE,
        free + ".[Cl;D1;+0:5]-" + carbonyl + "-" + phenoxy +
        ">>[NH:1]-[C:2](=[O:3])-[O:4].[ClH:5]",
        donor + ">>[NH2:1].Cl-[C:2](=[O:3])-[O:4]",
        "Use the free primary amine and phenyl chloroformate under cool dry conditions "
        "with non-nucleophilic base to trap formal HCl. Isolate the carbamate before "
        "adding another amine. Check hydrolysis, symmetric urea formation and possible "
        "O-acylation or cyclization even with a hindered tertiary alcohol.",
        ("Nc1ccccc1", "O=C(Cl)Oc1ccccc1"), (example, "Cl"),
    )
    for name, h, site, amine, product in (
        (_PRIMARY, 2, primary, "CCN", "CCNC(=O)Nc1ccccc1"),
        (_SECONDARY, 1, secondary, "N1CCC(O)(C)CC1", "O=C(Nc1ccccc1)N1CCC(O)(C)CC1"),
    ):
        partner = f"[NH{h};X3;+0;{site}:6]"
        attached = f"[NH{h-1};X3;+0;{site}:6]"
        yield (
            name,
            donor + "." + partner +
            f">>[NH:1]-[C:2](=[O:3])-[NH{h-1}:6].[OH:4]",
            bound + "-!@" + carbonyl + "-!@" + attached +
            f">>[NH:1]-[C:2](=[O:3])Oc1ccccc1.[NH{h}:6]",
            "Warm the isolated O-phenyl carbamate with the free amine under dry conditions. "
            "Net substitution releases phenol after proton transfer. Hindered or aryl "
            "amines may react slowly. Check hydrolysis, isocyanate formation, cyclization "
            "and competing O-capture; a tertiary alcohol is a conditional spectator.",
            (example, amine), (product, "Oc1ccccc1"),
        )


def _restrictions():
    # Restrictions apply per feed. The donor NH counts as one site on its own feed.
    nh = "[NH,NH2]"
    common = {
        "charge outside nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "isotopic hydrogen": "[#1;!0*]",
        "additional NH": f"{nh}.{nh}",
        "competing nucleophile": "[SH,nH,OH;!$(O-[CX4](-[#6])(-[#6])-[#6])]",
        "strained heterocycle": "[O,N;r3]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
        "anhydride": "C(=O)OC(=O)",
        "activated ester": "[#6]C(=O)O[c,N]",
        "aldehyde or ketone": "[$([CH,CH2]=O),$([#6]C(=O)[#6])]",
        "heterocumulene": "N=C=[O,S]",
        "Michael acceptor": "C=C-C=O",
    }
    halide = "C(=O)[F,Cl,Br,I]"
    return {
        _CAPTURE: {
            **common, "acyl halide on amine": f"{nh}.{halide}",
            "competing tertiary amine dealkylation": "[NX3;H0]([CX4])([CX4])[CX4]",
        },
        _PRIMARY: {**common, "acyl halide": halide},
        _SECONDARY: {**common, "acyl halide": halide},
    }
