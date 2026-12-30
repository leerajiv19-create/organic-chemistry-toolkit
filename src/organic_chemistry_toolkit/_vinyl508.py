"""Replace a vinylic halide with the terminal carbon of a supplied alkyne."""

_STEPS = tuple(f"Sonogashira coupling of a vinyl {x} with a terminal alkyne"
               for x in ("bromide", "iodide"))


def _families():
    vinyl = "[CH;D2;+0;$(C=C):1]"
    partner = "[C;D2;+0;$(C-[#6]):4]"
    for name, x in zip(_STEPS, ("Br", "I")):
        yield (
            name,
            vinyl + f"-[{x}:2].[CH;D1;+0:3]#" + partner +
            f">>[CH:1]-[CH0:3]#[C:4].[{x}H:2]",
            vinyl + "-[C;D2;+0:3]#" + partner + f">>[CH:1]{x}.[CH:3]#[C:4]",
            "Pd-catalyzed coupling with base. Assume retention of alkene geometry; "
            "check isomerization, alkyne homocoupling and dehalogenation. "
            "HX denotes the acid equivalent trapped by base.",
            ("CC=C" + x, "C#CC"), ("CC=CC#CC", x),
        )


def _restrictions():
    common = {
        "charged atom": "[!+0]", "thiol or sulfide": "[SX2]", "explicit hydrogen": "[#1]",
        "additional halide": "[Br,I].[Br,I]", "halide on alkyne": "[Br,I].C#C",
        "multiple alkynes": "C#C.C#C", "acyl halide": "C(=O)[Cl,Br,I]",
        "sulfonyl halide": "S(=O)(=O)[Cl,Br,I]", "other electrophile": "[CX4][Cl,Br,I]",
        "allene": "C=C=C", "free amine": "[NH,NH2;!$(N-C=O)]",
    }
    return {name: common.copy() for name in _STEPS}
