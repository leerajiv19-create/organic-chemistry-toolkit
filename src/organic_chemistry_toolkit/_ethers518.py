"""Distinguish oxygen transfer by displacement from terminal epoxide opening."""
from . import _couplings445 as coupling

_AZINE = "Mitsunobu ether formation with a 3-hydroxypyridine"
_OPEN = "terminal epoxide opening with a primary alcohol"
_STEPS = (_AZINE, _OPEN)


def _families():
    site = "[c;R1;+0;$(c1c[nH0;D2]ccc1):1]"
    yield (
        _AZINE,
        site + "-[OH;D1;+0:2]." + coupling._CENTER + "-[OH;D1;+0:4]"
        ">>[C@@:3]-[OH0:2]-[c:1].[OH2:4]",
        coupling._CENTER + "-!@[O;X2;D2;+0:2]-!@" + site + ">>[c:1]-[OH:2].[C@@:3]O",
        "PPh3 and DIAD in THF. Model O-substitution with inversion at the alcohol "
        "carbon. Compare ring N alkylation and elimination. The formal water oxygen "
        "enters phosphine oxide. Excludes 2- and 4-pyridone systems.",
        ("Oc1cccnc1", "CCO"), ("CCOc1cccnc1", "O"),
    )
    yield (
        _OPEN,
        "[O;D2:1]1[CH2:2][CH;$(C-[CX4]):3]1.[OH:4]-[CH2:5]-[#6:6]"
        ">>[OH:1]-[CH:3]-[CH2:2]-[OH0:4]-[CH2:5]-[*:6]",
        "[OH:1]-[CH;$(C(-[CX4])-[CX4]):3]-[CH2:2]-!@[O;D2:4]-[CH2:5]-[#6:6]"
        ">>[O:1]1[CH2:2][CH:3]1.[OH:4]-[CH2:5]-[*:6]",
        "Generate alkoxide from the primary alcohol. Model backside attack at "
        "terminal CH2, then protonate the retained epoxide oxygen. Compare internal "
        "attack and further epoxide opening by the product alkoxide.",
        ("CCC1CO1", "CCO"), ("CCC(O)COCC",),
    )


def _restrictions():
    return {
        _AZINE: {**coupling._restrictions()[coupling._ETHER],
                 "competing N-H": "[NH,NH2,nH]", "charge": "[!+0]"},
        _OPEN: {
            "charge": "[!+0]", "isotopic H": "[#1;!0*]",
            "other heteroatom": "[!#6;!#8;!#1]", "carbonyl": "C=O",
            "alkene or alkyne": "C=,#C", "peroxide": "OO",
            "additional OH": "[OH].[OH]", "other epoxide": "[O;r3].[O;r3]",
            "hydroxy epoxide": "[OH].[O;r3]",
        },
    }
