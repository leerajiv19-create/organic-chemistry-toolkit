"""Stepwise substitution of aryloxyphosphoryl dichlorides."""

_AMINE = "aryl phosphorodichloridate monoamination"
_ALCOHOL = "aryl phosphoramidochloridate alcoholysis"
_STEPS = (_AMINE, _ALCOHOL)


def _families():
    p = "[P;D4;+0;$(P(-[O;D2;+0]-c)=[O;D1;+0]):1]"
    chloride = "[Cl;D1;+0:2]"
    middle = p + "(-[Cl;D1;+0:2])-[NH;D2;+0;$(N-[CX4]):3]"
    example = "CCNP(=O)(Cl)Oc1ccccc1"
    yield (
        _AMINE,
        p + "(-[Cl;D1;+0:4])-" + chloride + ".[NH2;D1;+0;$(N-[CX4]):3]"
        ">>[P:1](-[Cl:4])-[NH:3].[ClH:2]",
        middle + ">>[P:1](-[Cl:2])Cl.[NH2:3]",
        "Add one equivalent of free primary alkylamine under dry, cooled "
        "conditions with a non-nucleophilic base. Limit further substitution; "
        "check for diamidate and hydrolysis. HCl is formal, trapped by base. "
        "Do not assign a phosphorus configuration.",
        ("O=P(Cl)(Cl)Oc1ccccc1", "CCN"), (example, "Cl"),
    )
    yield (
        _ALCOHOL,
        middle + ".[OH;D1;+0;$(O-[CX4;!H0]):4]"
        ">>[P:1](-[NH:3])-[OH0:4].[ClH:2]",
        p + "(-[NH;D2;+0;$(N-[CX4]):3])-!@[O;D2;+0;$(O-[CX4;!H0]):4]"
        ">>[P:1](-Cl)-[NH:3].[OH:4]",
        "Use the preformed phosphoramidochloridate with a primary or secondary "
        "alcohol and base under dry conditions, then work up. HCl is formal. "
        "Compare free alcohol sites and possible further phosphorylation. "
        "No site preference or phosphorus configuration assigned.",
        (example, "CCO"), ("CCNP(=O)(OCC)Oc1ccccc1", "Cl"),
    )


def _restrictions():
    common = {
        "charged input": "[!+0]",
        "additional phosphorus": "P.P",
        "free acid or phenol": "[OH]-[c,CX3,P,S]",
        "thiol or aromatic NH": "[SH,nH]",
        "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,F,I]",
        "aldehyde or ketone": "[$([CH]=O),$(C(=O)([#6])[#6])]",
        "epoxide": "[O;r3]",
        "anhydride": "C(=O)OC(=O)",
        "isocyanate or isothiocyanate": "N=C=[O,S]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "unprotected secondary amine": "[NH;!$(NC=O);!$(NP)]",
    }
    return {
        _AMINE: {**common, "free alcohol": "[OH]", "amine on phosphorus reagent": "P.[NH2]",
                 "multiple amino groups": "[NH2].[NH2]"},
        _ALCOHOL: {**common, "free amine": "[NH2;!$(NC=O)]",
                   "alcohol on phosphorus reagent": "P.[OH]"},
    }
