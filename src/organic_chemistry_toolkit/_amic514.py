"""Compare phthalic anhydride capture sites before dehydrating an amic acid."""

_OPEN = "phthalic anhydride opening with a primary-secondary diamine"
_CLOSE = "N-alkylphthalamic acid cyclodehydration"
_STEPS = (_OPEN, _CLOSE)


def _families():
    free = "[N;+0;$([NH2]-[CX4]),$([NH](-[CX4])-[CX4])"
    ring = "[c;$(c1ccccc1):3]:[c:4]"
    acid = "[C:1](=[O:2])-" + ring + "-[C:5](=[O:6])-[OH:7]"
    donor = "[C:1]1(=[O:2])-" + ring + "-[C:5](=[O:6])-[O:7]-1"
    amide = "[N;X3;+0;$([NH]-[CX4]),$([NH0](-[CX4])-[CX4]):8]"
    yield (
        _OPEN,
        donor + f".({free}:8].{free}:9])>>([N:8]-" + acid + ".[N:9])",
        "(" + amide + "-!@" + acid + f".{free}:9])>>" + donor.replace("[O:7]", "[OH0:7]")
        + ".([N:8].[N:9])",
        "Use limiting anhydride and excess free diamine under mild dry conditions, "
        "then neutral workup. Compare both amines and both acyl sites. Check "
        "salt formation and bis-acylation. Isolate the required amic acid.",
        ("O=C1OC(=O)c2ccccc21", "NC1CCCNC1"), ("O=C(O)c1ccccc1C(=O)NC1CCCNC1",),
    )
    imide = "[N;H0;$(N-[CX4]):8]1-[C:1](=[O:2])-" + ring + "-[C:5]-1=[O:6]"
    yield (
        _CLOSE,
        "[NH;D2;$(N-[CX4]):8]-!@" + acid + ">>" + imide + ".[OH2:7]",
        imide + ">>[NH:8]-[C:1](=[O:2])-[c:3]:[c:4]-[C:5](=[O:6])O",
        "Heat the isolated ortho amic acid with water removal. The amide N-H "
        "is required for neutral imide formation. Check competing amidation by "
        "other amines, salt formation and heat sensitivity.",
        ("O=C(O)c1ccccc1C(=O)NCC",), ("CCN1C(=O)c2ccccc2C1=O", "O"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "thiol": "[SH]",
        "alkyl halide": "[CX4][Cl,Br,I]", "extra carbonyl": "C=O.C=O.C=O",
        "epoxide": "[O;r3]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
    }
    return {
        _OPEN: {**common, "third nitrogen": "[#7].[#7].[#7]", "alcohol": "[OH]",
                "two primary sites": "[NH2].[NH2]", "two secondary sites": "[NH].[NH]",
                "amine on anhydride": "[#7].C=O"},
        _CLOSE: {**common, "multiple hydroxyls": "[OH].[OH]", "primary amine": "[NH2]",
                 "third nitrogen": "[#7].[#7].[#7]"},
    }
