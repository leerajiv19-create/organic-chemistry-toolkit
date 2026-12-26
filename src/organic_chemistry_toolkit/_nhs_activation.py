"""Carbodiimide activation of a single carboxyl group with explicit NHS."""

_ACTIVATE = "carboxylic acid activation with N-hydroxysuccinimide"
_STEPS = (_ACTIVATE,)


def _families():
    acyl = "[C;X3;+0;$(C-[#6]):1](=[O;D1;+0:2])"
    ring = "[N;D3;+0:5]1[C:6](=[O:7])[CH2:8][CH2:9][C:10]1=[O:11]"
    ester = acyl + "-!@[O;D2;+0:4]-" + ring
    yield (
        _ACTIVATE,
        acyl + "-[OH;D1;+0:3].[OH;D1;+0:4]-" + ring + ">>" + ester + ".[OH2:3]",
        ester + ">>" + acyl + "O.[OH:4]-" + ring,
        "N-hydroxysuccinimide (NHS) and a carbodiimide such as DCC. NHS supplies "
        "the ester bridge oxygen. Water is formal bookkeeping: the departing acid "
        "oxygen is assigned to the urea byproduct in the activation pathway. "
        "Check hydrolysis, N-acylurea formation and stereochemical stability.",
        ("CCC(=O)O", "ON1C(=O)CCC1=O"), ("CCC(=O)ON1C(=O)CCC1=O", "O"),
    )


def _restrictions():
    return {_ACTIVATE: {
        "multiple carboxylic acids": "C(=O)[OH].C(=O)[OH]",
        "charged group": "[!+0]",
        "competing alcohol or phenol": "[OH]-[#6;!$(C=O)]",
        "competing amine": "[NH,NH2,NH3;!$(NC=O)]",
        "thiol": "[SH]",
        "additional N-hydroxy group on acid": "N[OH].C(=O)[OH]",
        "acyl halide or anhydride": "[$(C(=O)[F,Cl,Br,I]),$(C(=O)OC=O)]",
        "epimerization-prone alpha amino acid": "N[CH]C(=O)[OH]",
    }}
