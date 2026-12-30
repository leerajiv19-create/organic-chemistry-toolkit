"""Phenolic sulfonates and conditional chlorosulfonation of activated arenes."""

from . import _transfer480

_PHENOL = "phenol O-sulfonylation with sulfonyl chloride"
_RING = "conditional chlorosulfonation of methoxyarenes or acetanilides"
_STEPS = (_PHENOL, _RING)


def _families():
    # Keep the entire carbon substituent on sulfur in either direction.
    sulfur = "[S;D4;+0;$(S-[CX4,c]):2](=[O;D1;+0:3])(=[O;D1;+0:4])"
    yield (
        _PHENOL,
        "[OH;D1;+0;$(O-c1ccccc1):1]." + sulfur + "-[Cl;D1;+0:5]"
        ">>[OH0:1]-[S:2](=[O:3])(=[O:4]).[ClH:5]",
        "[O;D2;+0;$(O-c1ccccc1):1]-!@" + sulfur +
        ">>[OH:1].[S:2](=[O:3])(=[O:4])Cl",
        "Add limiting alkyl or aryl sulfonyl chloride to phenol with base under dry "
        "conditions. Compare all phenolic sites for a single transfer; check further "
        "sulfonylation and hydrolysis. Base captures the formal HCl.",
        ("Oc1ccccc1", "CS(=O)(=O)Cl"), ("CS(=O)(=O)Oc1ccccc1", "Cl"),
    )
    # The activating group must be on the same (single) arene in both directions.
    activator = "[$(O(-c)-[CH3]),$(N(-c)-C(=O)[CH3]):7]"
    donor = _transfer480._SO2CL
    yield (
        _RING,
        "([cH;R1;$(c1ccccc1):1]." + activator + ").[OH:6]-" + donor +
        ">>([cH0:1]-[S:2](=[O:3])(=[O:4])-[Cl:5].[*:7]).[OH2:6]",
        "([cH0;R1;$(c1ccccc1):1]-" + donor + "." + activator +
        ")>>([cH:1].[*:7]).O-" + donor,
        "Controlled exposure to excess chlorosulfonic acid, conditional on methoxy "
        "and acetanilide survival. Check ether cleavage, deacetylation, further "
        "substitution and sulfonyl chloride hydrolysis. A sulfone can deactivate the "
        "ring. Compare all free positions without ranking. Water is formal balance only.",
        ("COc1ccc(S(C)(=O)=O)cc1", "O=S(=O)(O)Cl"),
        ("COc1ccc(S(C)(=O)=O)cc1S(=O)(=O)Cl", "O"),
    )


def _restrictions():
    chloride = "S(=O)(=O)Cl"
    # Narrow exceptions to the benzene rule: aryl OMe, NHAc and a C-bound
    # alkyl sulfone. Neither sulfoxides nor sulfonate esters qualify.
    ring = _transfer480._restrictions()[_transfer480._SULFONYL].copy()
    ring["heteroatom"] = "[N,n,o,s,P;!$([NH](-c)-C(=O)[CH3])]"
    ring["other sulfur"] = "c.[S;!$(S(=O)(=O)(-[CX4])-[#6])]"
    del ring["oxygen outside acid"]
    ring["oxygen outside methoxy, acetanilide or sulfone"] = (
        "c.[O;!$(O(-c)-[CH3]);!$(O=C(-[CH3])-[NH]-c);!$(O=S(=O)(-[CX4])-[#6])]"
    )
    return {
        _RING: ring,
        _PHENOL: {
            "nonphenolic hydroxyl": "[OH;!$(O-c1ccccc1)]",
            "hydroxy sulfonyl chloride": "[OH]." + chloride,
            "multiple sulfonyl chlorides": chloride + "." + chloride,
            "competing nitrogen": "[NH,NH2,nH]",
            "thiol": "[SH]", "peroxide": "OO", "epoxide": "[O;r3]",
            "acyl halide": "C(=O)[F,Cl,Br,I]", "alkyl halide": "[CX4][Cl,Br,I]",
            "charged site outside nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
            "isotopic hydrogen": "[#1;!0*]",
        },
    }
