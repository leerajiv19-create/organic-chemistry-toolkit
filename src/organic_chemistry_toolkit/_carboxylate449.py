"""Net carboxylate O-alkylation from two explicit neutral partners."""

_HALIDES = (("bromide", "Br"), ("chloride", "Cl"))
_STEPS = tuple(f"carboxylate SN2 ester formation with a primary alkyl {name}"
               for name, _ in _HALIDES)


def _families():
    acyl = "[C;X3;+0;$(C-[#6]):1](=[O;D1;+0:2])-!@"
    # Match the same CH2 in both directions. Allow benzyl and alpha-carbonyl
    # sites, but not neopentyl, allylic or propargylic substitutions.
    site = ("[CH2;D2;X4;+0;!$(C-[CX4]([#6])([#6])[#6]);"
            "$(C-[CX4]),$(C-c),$(C-C(=O)[#6,O,N]):4]")
    for name, (_, atom) in zip(_STEPS, _HALIDES):
        yield (
            name,
            acyl + "[OH;D1;+0:3]." + site + f"-[{atom};D1;+0:5]"
            ">>[C:1](=[O:2])-[OH0:3]-[C:4].[*H:5]",
            acyl + "[O;D2;+0:3]-!@" + site +
            f">>[C:1](=[O:2])-[OH:3].[C:4]-{atom}",
            "Form the carboxylate with K2CO3, then add the primary halide in "
            "dry DMF. SN2 at CH2; unactivated chlorides can be slow. Avoid "
            "strong base with alpha-halo carbonyls. Check competing acyl transfer "
            "with activated carbonyls such as imides. HX denotes formal acid "
            "before base capture. Mapping acid OH to ester oxygen represents "
            "one resonance-equivalent path, not isotope selectivity.",
            ("CC(=O)O", "CCC" + atom), ("CC(=O)OCCC", atom),
        )


def _restrictions():
    halide = "[CX4][Cl,Br,I]"
    return {name: {
        "additional hydroxyl": "[OH].[OH]",
        "acid or hydroxyl on halide partner": "[OH]." + halide,
        "multiple alkyl halides": halide + "." + halide,
        "charged partner": "[!+0]",
        "competing nitrogen": "[NH,NH2,nH,nX2,$([NX3;!$(NC=O)])]",
        "thiol or sulfide": "[SX2]",
        "epoxide": "[O;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "anhydride": "C(=O)OC(=O)",
        "sulfonate leaving group": "[CX4]OS(=O)=O",
        "aldehyde": "[CH]=O",
        "active methylene or methine": "C(=O)[CH,CH2]C(=O)",
        "isotopic hydrogen": "[#1;!0*]",
    } for name in _STEPS}
