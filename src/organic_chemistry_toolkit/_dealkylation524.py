"""Net chloroformate capture followed by chloride displacement at benzyl carbon."""

_TRANSFER = "N-debenzylative carbamoylation of a cyclic amine with a chloroformate"
_STEPS = (_TRANSFER,)


def _families():
    # Both ring arms must start with saturated methylenes. Exclude small
    # strained rings and bridgeheads where competing cleavage is different.
    nitrogen = "[NX3;H0;+0;R1;r5,r6;$(N(@[CH2])@[CH2]):1]"
    benzyl = "[CH2;!R;+0:2]-[c;$(c1ccccc1):3]"
    arm = "[C;D3:4](=[O:5])-[O;D2;+0:6]-[CH3,CH2,c:7]"
    group = "[C:4](=[O:5])-[O:6]-[*:7]"
    yield (
        _TRANSFER,
        nitrogen + "-!@" + benzyl + ".[Cl;D1:8]-" + arm +
        ">>[N:1]-" + group + ".[Cl:8]-[CH2:2]-[c:3]",
        nitrogen + "-!@" + arm + ">>[N:1]-Cc1ccccc1.Cl-" + group,
        "Dry chloroformate, then warm as needed. Net N-acylammonium formation "
        "and chloride displacement at the benzyl carbon give a carbamate and "
        "benzyl chloride. Check competing ring opening, other acylation sites "
        "and further reaction of benzyl chloride. No carbamate cleavage implied. "
        "The reverse benzyl arm is a hypothesis; verify the actual starting amine.",
        ("c1ccccc1CN1CCCCC1", "CCOC(=O)Cl"),
        ("CCOC(=O)N1CCCCC1", "ClCc1ccccc1"),
    )


def _restrictions():
    return {_TRANSFER: {
        "charged site": "[!+0]",
        "amine on chloroformate": "ClC(=O)O.[NX3;!$(NC=O)]",
        "other amine": "[NX3;!$(NC=O);!$(NS(=O)=O)].[NX3;!$(NC=O);!$(NS(=O)=O)]",
        "free OH or SH": "[OH,SH]",
        "multiple acyl chlorides": "C(=O)Cl.C(=O)Cl",
        "reactive alkyl halide": "[CX4][Cl,Br,I]",
        "strained ether": "[O;r3]",
        "additional acyl or sulfonyl halide": "[$(C(=O)[Br,I,F]),$(S(=O)(=O)Cl)]",
        "primary amide": "[NH2]C=O",
        "organometallic": "[#6][Li,Mg,Zn]",
    }}
