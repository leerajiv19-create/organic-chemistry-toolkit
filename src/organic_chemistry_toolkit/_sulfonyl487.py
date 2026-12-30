"""Competing monosulfonylations of a primary and a secondary aryl amine."""

_STEPS = (
    "primary aniline sulfonylation alongside a secondary aryl amine",
    "secondary aryl amine sulfonylation alongside a primary aniline",
)
_RIVALS = dict(zip(_STEPS, reversed(_STEPS)))

_SULFONYL = "[#6:1]-[S;D4;+0:2](=[O;D1;+0:3])(=[O;D1;+0:4])"
_SITES = ("$(N-c)", "$(N(-c)-[c,CX4])")


def _families():
    for name, h, site, other, product in zip(
        _STEPS, (2, 1), _SITES, reversed(_SITES),
        ("CS(=O)(=O)Nc1ccc(Nc2ccccc2)cc1", "Nc1ccc(N(S(C)(=O)=O)c2ccccc2)cc1"),
    ):
        free = f"[NH{h};X3;+0;{site}:5]"
        bound = f"[NH{h-1};X3;+0;{site}:5]"
        # Keep the other NH on this same molecule in both directions.
        spectator = f".[NH{3-h};X3;+0;{other}:7])"
        yield (
            name,
            _SULFONYL + "-[Cl;D1;+0:6].(" + free + spectator +
            f">>([*:1]-[S:2](=[O:3])(=[O:4])-[NH{h-1}:5].[N:7]).[ClH:6]",
            "(" + _SULFONYL + "-!@" + bound + spectator +
            f">>[*:1]-[S:2](=[O:3])(=[O:4])Cl.([NH{h}:5].[N:7])",
            "Add limiting sulfonyl chloride to the free diamine with base under dry "
            "conditions. Base traps the formal HCl. Compare both aryl nitrogens; "
            "check protection needs, hydrolysis and further sulfonylation.",
            ("CS(=O)(=O)Cl", "Nc1ccc(Nc2ccccc2)cc1"), (product, "Cl"),
        )


def _restrictions():
    chloride = "S(=O)(=O)Cl"
    free = "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]"
    return {name: {
        "amino sulfonyl chloride": f"{free}.{chloride}",
        "multiple sulfonyl chlorides": f"{chloride}.{chloride}",
        "additional free amine": f"{free}.{free}.{free}",
        "other nucleophile": "[OH,SH,nH]",
        "charged site outside nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "isotopic hydrogen": "[#1;!0*]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]",
    } for name in _STEPS}
