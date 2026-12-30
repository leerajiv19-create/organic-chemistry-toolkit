"""Explicit 3,4-dihydro-2H-pyran (DHP) capture and THP ether hydrolysis."""

_PROTECT = "Dihydropyran THP alcohol protection"
_RELEASE = "THP alcohol deprotection"
_STEPS = (_PROTECT, _RELEASE)


def _families():
    # Retain the entire R-O bond, including the spatial arrangement at R.
    # Exclude hemiacetals and tertiary sites prone to acid-promoted ionization.
    # Map 1 is the new center for planning._local_configurations.
    site = "[CX4;+0;!H0;!$(C(-O)-[O,N,S,F,Cl,Br,I]):3]-"
    alcohol = site + "[OH;D1;+0:2]"
    tail = "-[CH2;D2;+0:5]-[CH2;D2;+0:6]-[CH2;D2;+0:7]-[O;D2;+0:8]-1"
    dhp = "[CH;D2;+0:1]1=[CH;D2;+0:4]" + tail
    ether = site + "[O;D2;+0:2]-!@[CH;D3;+0:1]1-[CH2;D2;+0:4]" + tail
    ring = "[CH:1]1[CH2:4][CH2:5][CH2:6][CH2:7][O:8]1"
    protected = "[C:3][OH0:2]" + ring
    free = "[C:3][OH:2]"
    inputs = ("CCO", "O1C=CCCC1")
    product = ("CCOC1CCCCO1",)
    yield (
        _PROTECT,
        alcohol + "." + dhp + ">>" + protected,
        ether + ">>" + free + ".[CH:1]1=[CH:4][CH2:5][CH2:6][CH2:7][O:8]1",
        "Unsubstituted DHP, catalytic PPTS under dry conditions. Net protonation at "
        "C3 and alcohol capture at C2; the new acetal configurations are unranked. "
        "A tertiary aniline may bind acid; check catalyst availability.",
        inputs, product,
    )
    # Match the full auxiliary before dropping it. The reverse proposal adds
    # only a conventional unlabeled THP group, never an inferred isotope.
    yield (
        _RELEASE,
        ether + ">>" + free + ".O=[CH:1][CH2:4][CH2:5][CH2:6][CH2:7][OH:8]",
        alcohol + ">>[C:3][OH0:2]C1CCCCO1",
        "Dilute aqueous acid then neutral workup. Net hydrolysis of an unsubstituted "
        "THP ether; show 5-hydroxypentanal in its open form (cyclic hemiacetal "
        "equilibrium). Carbonyl oxygen from water, neglecting exchange.",
        product, ("CCO", "O=CCCCCO"),
    )


def _restrictions():
    acetal = "[CX4](-O)-O"
    acid_sensitive = {
        "epoxide": "[O;r3]1CC1",
        "silyl ether": "[Si]-O-[#6]",
        "tert-alkyl ether or ester": "O-[CX4](-[#6])(-[#6])-[#6]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "organometallic": "[#6]-[Li,Mg,Zn]",
    }
    return {
        _PROTECT: {
            **acid_sensitive,
            "existing acetal or ketal": acetal,
            "multiple hydroxyls": "[OH].[OH]",
            "free amine": "[NX3;+0;!$(N-[C,S,P]=[O,S]);!$(N(-c)(-[CX4])-[CX4])]",
            "free thiol": "[SH]",
            "competing enol ether on alcohol": "[OH].C=C-O",
        },
        _RELEASE: {
            **acid_sensitive,
            "multiple acetal or ketal centers": f"{acetal}.{acetal}",
            "enol ether": "C=C-O",
        },
    }
