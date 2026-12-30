"""Conditional Pd coupling to secondary dialkylamines, including bridged rings."""
from . import _aryl500


_STEPS = tuple(f"aryl {x} coupling with a secondary dialkylamine" for x in ("bromide", "iodide"))


def _families():
    aryl = "[c;+0;$(c1ccccc1):1]"
    # Keep both N-C bonds implicit so a cyclic donor remains one component.
    alkyl = ";+0;$(N(-[CX4;+0])-[CX4;+0]):3]"
    for name, x in zip(_STEPS, ("Br", "I")):
        yield (
            name,
            aryl + f"-[{x};D1;+0:2].[NH;D2" + alkyl + ">>[c:1]-[NH0:3].[*H:2]",
            aryl + "-!@[NH0;D3" + alkyl + f">>[c:1]{x}.[NH:3]",
            "Pd catalyst, suitable phosphine ligand and base. Couple the secondary "
            "amine at its N-H bond. Check steric inhibition, coordination, beta-hydride "
            "elimination and dehalogenation. With two halides limit the amine; compare "
            "other sites and double coupling. Check aryl chloride activation. "
            "HX denotes formal acid before base capture. No site ranking.",
            (x + "c1ccccc1", "C1COCCN1"), ("c1ccc(N2CCOCC2)cc1", x),
        )


def _restrictions():
    blocks = _aryl500._restrictions()
    return {name: blocks[primary] for name, primary in zip(_STEPS, _aryl500._STEPS, strict=True)}
