"""Explicit halide inventory for primary Finkelstein substitutions."""

_HALIDES = (("chloride", "Cl"), ("bromide", "Br"))
_STEPS = tuple(f"primary alkyl {name} exchange with iodide ion" for name, _ in _HALIDES)


def _families():
    site = ("[CX4;+0;H3,$([CH2]-[#6]);!$(C-[CX4]([#6])([#6])[#6]);"
            "!$(C-C=C);!$(C-C#C):1]")
    for name, (_, atom) in zip(_STEPS, _HALIDES):
        yield (
            name,
            site + f"-[{atom};D1;+0:2].[I;D0;-1:3]>>[C:1]-[I+0:3].[{atom}-:2]",
            site + f"-[I;D1;+0:3]>>[C:1]{atom}.[I-:3]",
            "Iodide ion, typically NaI in dry acetone. SN2 at methyl or accessible "
            "primary carbon; precipitation of the sodium salt can drive exchange. "
            "Sodium is a spectator. Check solubility and competing substitution.",
            ("CCC" + atom, "[I-]"), ("CCCI", f"[{atom}-]"),
        )


def _restrictions():
    return {name: {
        "multiple alkyl leaving groups": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "charged organic substrate": "[!+0;!$([I-;D0])]",
        "sulfonate ester": "COS(=O)=O",
        "reactive acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,I]",
        "epoxide": "[O;r3]",
        "competing nitrogen": "[nX2,$([NX3;!$(NC=O)])]",
        "thiol or sulfide": "[SX2]",
    } for name in _STEPS}
