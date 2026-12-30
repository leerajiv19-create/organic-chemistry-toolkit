"""Five- and six-membered lactams by intramolecular amide N-alkylation."""

_HALIDES = (("Cl", "chloro"), ("Br", "bromo"), ("I", "iodo"))
_STEPS = tuple(f"{size}-membered lactam closure of an omega-{word}amide"
               for size in (5, 6) for _, word in _HALIDES)


def _families():
    names = iter(_STEPS)
    for size in (5, 6):
        chain = "".join(f"-[CH2;D2;+0:{i}]" for i in range(4, size + 2))
        backbone = "-[C;+0:2](=[O;D1;+0:3])" + chain
        feed = "[NH;D2;+0;$(N-!@[CX4,c]);!R:1]" + backbone
        product = "[NH0;D3;+0;$(N-!@[CX4,c]):1]1" + backbone + "-1"
        for x, _ in _HALIDES:
            yield (
                next(names), feed + f"-[{x};D1;+0:8]>>" + product + ".[*H:8]",
                product + ">>[NH:1]" + backbone + x,
                "Deprotonate the secondary amide with strong base under dilute, dry "
                "conditions. Intramolecular N displacement at a primary carbon gives "
                "the lactam. HX is formal before base capture. Check O-alkylation, "
                "elimination, intermolecular alkylation and quaternization of any "
                "tertiary amines. No selectivity or conversion assigned.",
                ("CCNC(=O)" + "C" * (size - 2) + x,),
                ("CCN1C(=O)" + "C" * (size - 2) + "1", x),
            )


def _restrictions():
    return {name: {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "additional carbonyl": "C=O.C=O", "other NH": "[NH,NH2,nH].[NH,NH2,nH]",
        "other protic group": "[OH,SH]", "sulfide": "[SX2]",
        "epoxide or aziridine": "[O,N;r3]", "additional halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "sulfonate": "OS(=O)=O", "peroxide": "OO", "terminal alkyne": "[CH]#C",
        "base-sensitive center": "[$(C=C-C#N),$(C=N),$(C#N)]",
    } for name in _STEPS}
