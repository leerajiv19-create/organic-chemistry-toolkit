"""Conditional palladium-mediated diaryl ether construction."""

_STEPS = ("aryl chloride O-arylation of a phenol",)


def _families():
    yield (
        _STEPS[0],
        "[c:1]-[Cl:2].[c:3]-[OH;+0:4]>>[c:1]-[OH0:4]-[c:3].[ClH:2]",
        "[c:1]-!@[O;D2;+0:4]-!@[c:3]>>[c:1]Cl.[c:3][OH:4]",
        "Pd catalyst with a suitable bulky phosphine and carbonate base. "
        "Model phenoxide coupling; carbonate favors deprotonating phenol over "
        "an aliphatic alcohol. Check competing alcohol arylation and ligand "
        "compatibility. HCl denotes the acid equivalent before neutralization.",
        ("Clc1ccccc1", "Oc1ccccc1"), ("c1ccc(Oc2ccccc2)cc1", "Cl"),
    )


def _restrictions():
    return {_STEPS[0]: {
        "multiple reaction sites on one partner": "cCl.c[OH]",
        "competing aryl halide": "c[Br,I]",
        "alkyl leaving group": "[CX4][Cl,Br,I]",
        "amine or N-H": "[NH,NH2,nH]",
        "thiol or sulfide": "[SX2]",
        "free acid": "[C,S,P](=O)[OH]",
        "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,F]",
        "boron coupling partner": "[#5]",
        "charged partner": "[!+0]",
    }}
