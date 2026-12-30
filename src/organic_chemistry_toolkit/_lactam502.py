"""Conditional benzylic N-alkylation followed by five-membered ester aminolysis."""

_SUBSTITUTIONS = tuple(
    f"primary amine substitution of an ortho-{halo}methyl aromatic ester"
    for halo in ("chloro", "bromo", "iodo")
)
_CLOSURES = tuple(
    f"N-substituted fused lactam formation from an ortho-aminomethyl {arm} ester"
    for arm in ("methyl", "ethyl")
)
_STEPS = _SUBSTITUTIONS + _CLOSURES


def _families():
    # Require a shared six-membered aromatic edge, also after fusion.
    ring = "$(c1:c:[c,n]:[c,n]:[c,n]:[c,n]:1)"
    edge = f"[c;R1;+0;{ring}:3]:[c;R1;+0:4]"
    acyl = edge + "-[CX3;+0:5](=[O;D1;+0:6])-[O;D2;+0:7]-"
    ester = "[CH2;D2;+0:2]-" + acyl + "[CH3,$([CH2]-[CH3]);X4;+0:8]"
    retained = "[CH2:2]-[c:3]:[c:4]-[C:5](=[O:6])-[O:7]-[C:8]"
    primary = "[NH2;D1;+0;$(N-[CX4,c]):1]"
    secondary = "[NH;D2;+0;$(N(-[CX4,c])-[CH2]-c):1]-"
    for name, halide in zip(_SUBSTITUTIONS, ("Cl", "Br", "I")):
        yield (
            name,
            f"[{halide};D1;+0:9]-" + ester + "." + primary +
            ">>[NH:1]-" + retained + f".[{halide}H:9]",
            secondary + ester + ">>" + halide + "-" + retained + ".[NH2:1]",
            "Add the benzylic halide slowly to excess free primary amine in "
            "acetonitrile with carbonate, then recover the free secondary amine. "
            "HX denotes formal acid before neutralization. Check overalkylation, "
            "azine N-alkylation, direct ester aminolysis and early cyclization. "
            "Anilines may react slowly; the open ester may be transient. Trap HX "
            "promptly to avoid acid cleavage of a spectator Boc group.",
            ("COC(=O)c1ccccc1C" + halide, "CCN"),
            ("COC(=O)c1ccccc1CNCC", halide),
        )

    fused = ("[N;D3;+0;$(N(-[CX4,c])(-C=O)-[CH2]-c):1]1-[CH2;D2;+0:2]-"
             f"[c;R2;+0;{ring}:3]:[c;R2;+0:4]-[CX3;+0:5]1=[O;D1;+0:6]")
    for name, alkyl, arm in zip(_CLOSURES, ("C", "CC"),
                                ("[CH3:8]", "[CH2:8]-[CH3:9]")):
        yield (
            name,
            secondary + "[CH2;D2;+0:2]-" + acyl + arm +
            ">>[NH0:1]1-[CH2:2]-[c:3]:[c:4]-[C:5]1=[O:6].[OH:7]-" + arm,
            fused + ">>[NH:1]-[CH2:2]-[c:3]:[c:4]-[C:5](=[O:6])O" + alkyl,
            "Warm the dilute free secondary amino ester and remove the alcohol. "
            "Intramolecular attack, proton transfer and tetrahedral collapse "
            "release ROH. Check hydrolysis, intermolecular aminolysis and slow "
            "closure with hindered or N-aryl substrates. Avoid strong acid or "
            "prolonged heating when a Boc group must survive.",
            (alkyl + "OC(=O)c1ccncc1CNCC",), ("CCN1Cc2cnccc2C1=O", alkyl + "O"),
        )


def _restrictions():
    # A protected amine is not a second free donor. Exempt only the
    # carbamate carbonyl of an intact Boc group from the carbonyl count.
    nitrogen = "[N;!$(NC(=O)OC([CH3])([CH3])[CH3])]"
    carbonyl = "[C;!$(C(=O)(N)OC([CH3])([CH3])[CH3])]=O"
    common = {
        "charged site": "[!+0]", "exchangeable hydrogen label": "[#1]-[N,O]",
        "second carbonyl": carbonyl + "." + carbonyl,
        "additional nitrogen": nitrogen + "." + nitrogen,
        "extra nucleophile": "[OH,nH,S,s]", "epoxide or peroxide": "[$([O;r3]),$(OO)]",
        "activated aryl halide": "[$(n:c-[F,Cl,Br,I]),$(n:c:c:c-[F,Cl,Br,I]),"
        "$(O=C-c:c-[F,Cl,Br,I]),$(O=C-c:c:c:c-[F,Cl,Br,I])]",
        "other electrophile": "[$(C=N),$(C#N),$(C=C-C=O),$(C(=O)[F,Cl,Br,I])]",
    }
    handle = "[CX4][Cl,Br,I]"
    substitution = {
        **common, "multiple alkyl halides": handle + "." + handle,
        "amine on electrophile or haloamine": "N." + handle,
        "carbonyl on amine or amino ester electrophile": "N." + carbonyl,
    }
    closure = {**common, "residual alkyl halide": handle}
    return {**dict.fromkeys(_SUBSTITUTIONS, substitution), **dict.fromkeys(_CLOSURES, closure)}
