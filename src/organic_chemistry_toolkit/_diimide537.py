"""Net diimide reduction of a single isolated terminal alkene."""

_REDUCE = "diimide reduction of an isolated terminal alkene"


def _families():
    end = "[CH2;D1;+0:1]=[CH;D2;+0;$(C-[CX4]):2]"
    reduced = "[CH3;D1;+0:1]-[CH2;D2;+0;$(C-[CX4]):2]"
    yield (
        _REDUCE, end + ">>[CH3:1]-[CH2:2]",
        reduced + ">>[CH2:1]=[CH:2]",
        "Generate diimide from dipotassium azodicarboxylate and acetic acid. "
        "Net syn hydrogen transfer to the terminal alkene; nitrogen and "
        "generator residues omitted. Avoid free hydrazine with aldehydes. "
        "Check acid sensitivity, incomplete conversion and competing reductions.",
        ("C=CCc1ccc(C=O)cc1",), ("CCCc1ccc(C=O)cc1",),
    )


def _restrictions():
    return {_REDUCE: {
        "second alkene": "C=C.C=C", "alkyne": "C#C", "imine or azo": "[C,N]=N",
        "acid-sensitive acetal": "[CX4]([O;H0])[O;H0]", "epoxide": "[O;r3]",
        "silyl ether": "O[Si]", "tert-butyl ester or ether": "OC(C)(C)C",
        "activated acyl donor": "[C,S](=O)[F,Cl,Br,I]", "charged site": "[!+0]",
        "explicit hydrogen": "[#1]",
    }}
