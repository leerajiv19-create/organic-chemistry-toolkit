"""Single pyrrolic N site, primary benzylic halide and exact reverse cuts."""

_HALIDES = (("Br", "bromide"), ("Cl", "chloride"), ("I", "iodide"))
_STEPS = tuple(f"pyrrole or indole N-alkylation with a benzyl {label}" for _, label in _HALIDES)


def _families():
    # Recursive queries preserve substituted and fused ring atoms without
    # rebuilding the aromatic system or interchanging azole nitrogens.
    donor = "[nH;D2;+0;$(n1cccc1):1]"
    attached = "[nH0;D3;+0;$(n1cccc1):1]"
    benzyl = "[CH2;D2;+0;$(C-c1ccccc1):2]"
    for name, (x, _) in zip(_STEPS, _HALIDES):
        yield (
            name,
            donor + "." + benzyl + f"-[{x};D1;+0:3]>>[nH0:1]-[C:2].[*H:3]",
            attached + "-!@" + benzyl + f">>[nH:1].[C:2]-{x}",
            "Assume dry NaH preformation of the pyrrolic anion, then a primary "
            "benzyl halide. Net N substitution; HX is formal bookkeeping for "
            "the removed proton and leaving group, not free acid under NaH. "
            "Compare C alkylation and competing sites; no preference assigned.",
            ("c1cc[nH]c1", x + "Cc1ccccc1"), ("c1ccc(Cn2cccc2)cc1", x),
        )


def _restrictions():
    halide = "[CX4][Cl,Br,I]"
    blocked = {
        "multiple pyrrolic sites": "[nH].[nH]",
        "additional alkyl halide": f"{halide}.{halide}",
        "intramolecular substitution": f"[nH].{halide}",
        "competing protic site": "[O,S;!H0]",
        "competing amine or aza nitrogen": "[N,nH0]",
        "charged site": "[!+0]",
        "terminal alkyne": "[CH]#C",
        "epoxide": "C1CO1",
        "other electrophile": "[C,S](=O)[Cl,Br,I]",
        "aldehyde or ketone": "[CX3;H1,$(C([#6])[#6])]=O",
        "enolizable ester": "[CX4;!H0]C(=O)O",
        "thioether": "[SX2]",
    }
    return {name: blocked.copy() for name in _STEPS}
