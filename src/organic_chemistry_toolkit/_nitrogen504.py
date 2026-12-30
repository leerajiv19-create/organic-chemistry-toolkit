"""Ammonia capture and removal of a supplied trityl group."""
from . import _azole487

_AMIDINE = "activated nitrile addition of ammonia to an amidine"
_TRITYL = "azole N-trityl deprotection"
_STEPS = (_AMIDINE, _TRITYL)


def _families():
    yield (
        _AMIDINE,
        "[C;D2;+0;$(C-[#6]):1]#[N;D1;+0:2].[NH3;D0;+0:3]"
        ">>[C:1](=[NH:2])-[NH2:3]",
        "[C;D3;+0;$(C-[#6]):1](=[NH;D1;+0:2])-[NH2;D1;+0:3]"
        ">>[C:1]#[NH0:2].[NH3:3]",
        "Use an activated nitrile and ammonia under Lewis acid promotion, then "
        "aqueous workup and basification. Activation is required; ammonia alone "
        "need not add. Check competing coordination and hydrolysis. The neutral "
        "drawing uses the original nitrile nitrogen for NH, ammonia for NH2; "
        "proton exchange can change the tautomer. No E/Z preference.",
        ("N#Cc1ccccc1", "N"), ("NC(=N)c1ccccc1",),
    )
    phenyl = "$(c1[cH][cH][cH][cH][cH]1)"
    arm = f"[C;D4;!R;+0:2](-[c;{phenyl}:3])(-[c;{phenyl}:4])-[c;{phenyl}:5]"
    yield (
        _TRITYL,
        _azole487._BOUND + arm + ">>[nH:1].O-[C:2](-[c:3])(-[c:4])-[c:5]",
        _azole487._FREE + ">>[nH0:1]-C(c1ccccc1)(c1ccccc1)c1ccccc1",
        "Mild aqueous acid followed by neutralization. Water traps the "
        "triphenylmethyl fragment as triphenylmethanol. Check retrapping and "
        "acid-sensitive groups. Show NH at the original attachment site only; "
        "no tautomer preference.",
        ("c1ccc(C(c2ccccc2)(c2ccccc2)n2ccnc2)cc1",),
        ("[nH]1ccnc1", "OC(c1ccccc1)(c1ccccc1)c1ccccc1"),
    )


def _restrictions():
    trityl = _azole487._restrictions()[_azole487._THP].copy()
    trityl.pop("N- or S-trityl group")
    trityl["competing N,O-acetal"] = "[CX4](-O)-[N,n]"
    trityl["multiple trityl groups"] = "[N,n,S,O]-C(-c)(-c)-c.[N,n,S,O]-C(-c)(-c)-c"
    return {
        _TRITYL: trityl,
        _AMIDINE: {
            "charge": "[!+0]", "explicit hydrogen": "[#1]", "carbonyl": "C=O",
            "other electrophile": "[$(C=S),$(C=N),$(S(=O)[Cl,Br,F]),$([O,N;r3])]",
            "conjugated alkene": "C=C-C#N", "alkyl halide": "[CX4][Cl,Br,I]",
            "activated aryl halide": "[$(n:c-[F,Cl,Br,I]),$(n:c:c:c-[F,Cl,Br,I]),"
                                      "$(N#C-c:c-[F,Cl,Br,I]),$(N#C-c:c:c:c-[F,Cl,Br,I])]",
            "protic site": "[OH,SH,NH,NH2,nH]", "acid-sensitive site": "[$(O[CX4]O),$(O[Si])]",
        },
    }
