"""Retain a trifluoroacetyl arm through other transformations before hydrolysis."""

_STEPS = ("N-trifluoroacetyl release of a primary alkylamine",
          "N-trifluoroacetyl release of a secondary dialkylamine")


def _families():
    for name, group, h, feed, product in zip(
        _STEPS, ("$(N-[CX4])", "$(N(-[CX4])-[CX4])"), (1, 0),
        ("CCNC(=O)C(F)(F)F", "O=C(N1CCCCC1)C(F)(F)F"), ("CCN", "N1CCCCC1"),
    ):
        site = f";X3;+0;{group}:1]"
        yield (
            name,
            f"[NH{h}" + site + "-!@[C:2](=[O;D1:3])-[C:4]([F:5])([F:6])[F:7]"
            f">>[NH{h+1}:1].[C:2](=[O:3])(O)-[C:4]([F:5])([F:6])[F:7]",
            f"[NH{h+1}" + site + f">>[NH{h}:1]C(=O)C(F)(F)F",
            "Mild aqueous base, then workup. Hydrolyze the electron-poor "
            "trifluoroacetamide. Water supplies the added oxygen. Free amine and "
            "trifluoroacetic acid denote neutral forms after separation. Check "
            "other base-sensitive groups. The free amine alone cannot identify "
            "the discarded protecting group.",
            (feed,), (product, "O=C(O)C(F)(F)F"),
        )


def _restrictions():
    return {name: {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "other carbonyl": "C=O.C=O",
        "alkyl halide": "[CX4][Cl,Br,I]", "sulfonate": "OS(=O)=O", "epoxide": "[O;r3]",
        "peroxide": "OO", "silicon": "[Si]", "sulfonyl halide": "S(=O)(=O)[Cl,Br,F]",
    } for name in _STEPS}
