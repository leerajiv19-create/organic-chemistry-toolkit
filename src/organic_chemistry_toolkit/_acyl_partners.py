"""Build matched acid activation and acyl substitution rules from donor roles."""

_THIONYL = "carboxylic acid activation with thionyl chloride"
_OXALYL = "carboxylic acid activation with oxalyl chloride"
_ACTIVATIONS = (_THIONYL, _OXALYL)
_THIOLYSIS = tuple(f"acid {name} thiolysis" for name in ("chloride", "bromide"))
_STEPS = (*_ACTIVATIONS, *_THIOLYSIS)


def _families():
    # Carbonyl oxygen is retained formally. This is not a prediction of
    # oxygen exchange in an activated acid or of labelled chloride preference.
    acyl = "[#6:1]-[CX3;H0;+0:2](=[O;D1;+0:3])"
    acid = acyl + "-[OH;D1;+0:4]"
    for name, donor, byproducts, reagent, extras in (
        (_THIONYL, "[Cl;D1:5]-[S;D3;+0:6](=[O;D1:7])-[Cl;D1:8]",
         "[O:7]=[S:6]=[OH0:4]", "O=S(Cl)Cl", ("O=S=O",)),
        (_OXALYL, "[Cl;D1:5]-[C;D3;+0:6](=[O;D1:7])-[C;D3;+0:9](=[O;D1:10])-[Cl;D1:8]",
         "[C-:6]#[O+:7].[O:10]=[C:9]=[OH0:4]", "O=C(Cl)C(=O)Cl", ("[C-]#[O+]", "O=C=O")),
    ):
        yield (
            name, acid + "." + donor + ">>" + acyl + "-[Cl:5].[ClH:8]." + byproducts,
            acyl + "-[Cl;D1;+0:5]>>" + acyl + "-O." +
            ("[Cl:5]S(=O)Cl" if name == _THIONYL else "[Cl:5]C(=O)C(=O)Cl"),
            "Dry activation of one carboxylic acid. Remove excess reagent before adding nucleophile. "
            "Gas and HCl coproducts are formal; oxygen exchange and epimerization are not predicted.",
            ("CCC(=O)O", reagent), ("CCC(=O)Cl", "Cl", *extras),
        )
    # Only an S-H site on carbon, never thioacid, disulfide or sulfide.
    sulfur = "[SH;D1;+0:5]-[CX4,c;+0:6]"
    thioester = acyl + "-!@[S;D2;+0:5]-[CX4,c;+0:6]"
    for name, halogen in zip(_THIOLYSIS, ("Cl", "Br")):
        yield (
            name, acyl + f"-[{halogen};D1;+0:4]." + sulfur +
            ">>" + acyl + "-[SH0:5]-[*:6].[*H:4]",
            thioester + ">>" + acyl + halogen + "." + sulfur,
            "Dry acyl halide and thiol with a separate amine base. Net sulfur addition and "
            "halide elimination; HX denotes the acid equivalent before trapping. "
            "Check thiol oxidation, competing substitution and epimerization.",
            ("CCC(=O)" + halogen, "CS"), ("CCC(=O)SC", halogen),
        )


def _restrictions():
    competing = {
        "free amine": "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]",
        "alcohol or phenol": "[CX4,c][OH]",
        "epoxide": "[O;r3]", "sulfonyl halide": "S(=O)(=O)[Cl,Br]",
        "charged nucleophile": "[O-,N-,S-]",
    }
    activation = {
        **competing, "multiple acids": "C(=O)[OH].C(=O)[OH]", "thiol": "[SH]",
        "amide": "NC=O", "sulfoxide": "[#6][SX3](=O)[#6]",
        "acid bearing an acyl halide": "C(=O)[OH].C(=O)[Cl,Br]",
        "acid-sensitive mask": "[$([CX4](-O)-O),$(O[Si]),$(OC([CH3])([CH3])[CH3])]",
    }
    thiolysis = {
        **competing, "free acid": "[C,S](=O)[OH]", "multiple thiols": "[SH].[SH]",
        "multiple acyl halides": "C(=O)[Cl,Br].C(=O)[Cl,Br]",
        "competing alkyl halide": "[CX4][Cl,Br,I]", "Michael acceptor": "C=C-C=O",
        "thiol on acyl donor": "[SH].C(=O)[Cl,Br]",
    }
    return {**{name: activation.copy() for name in _ACTIVATIONS},
            **{name: thiolysis.copy() for name in _THIOLYSIS}}
