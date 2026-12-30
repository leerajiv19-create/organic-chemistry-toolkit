"""Net periodate cleavage of a terminal vicinal diol to a ketone."""

_CLEAVE = "periodate cleavage of a terminal primary-tertiary diol"
_STEPS = (_CLEAVE,)


def _families():
    yield (
        _CLEAVE,
        "[OH;D1:1]-[CH2;R0:2]-[CX4;$(C(-[#6])(-[#6])-[#6]):3]-[OH;D1:4]"
        ">>[C:3]=[OH0:4].[CH2:2]=[OH0:1]",
        "[C;D3;$(C(-[#6])-[#6]):3]=[O;D1:4]>>[OH:4]-[C:3]CO",
        "Aqueous periodate, then workup. The terminal CH2OH becomes formaldehyde; "
        "the tertiary alcohol becomes a ketone. Assume cyclic periodate ester "
        "formation and no oxygen exchange. Inorganic products omitted. The reverse "
        "proposal does not determine the lost center's configuration.",
        ("OCC1(O)CCCC1",), ("O=C1CCCC1", "C=O"),
    )


def _restrictions():
    return {_CLEAVE: {
        "additional hydroxyl": "[OH].[OH].[OH]", "charged site": "[!+0]",
        "oxidizable nitrogen or sulfur": "[N,nH,#16]", "another carbonyl": "C=O",
        "nonaromatic unsaturation": "C=,#C", "peroxide": "OO", "explicit hydrogen": "[#1]",
    }}
