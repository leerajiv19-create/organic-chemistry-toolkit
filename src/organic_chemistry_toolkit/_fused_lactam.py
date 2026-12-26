"""Conditional nitrile hydrogenation and five-membered lactam closure."""

_REDUCE = "nitrile hydrogenation of an ortho-cyano aromatic ester"
_METHYL = "fused lactam formation by intramolecular methyl ester aminolysis"
_ETHYL = "fused lactam formation by intramolecular ethyl ester aminolysis"
_STEPS = (_REDUCE, _METHYL, _ETHYL)


def _families():
    # A shared aromatic edge, not two carbons across a biaryl single bond.
    ring = "$(c1:c:[c,n]:[c,n]:[c,n]:[c,n]:1)"
    edge = f"[c;R1;+0;{ring}:3]:[c;R1;+0:4]"
    acyl = edge + "-[CX3;+0:5](=[O;D1;+0:6])-[O;D2;+0:7]-"
    nitrile = "[NX1;+0:1]#[CX2;+0:2]-"
    amine = "[NH2;D1;+0:1]-[CH2;D2;+0:2]-"
    arm = "[CH3,$([CH2]-[CH3]);X4;+0:8]"
    retained = "[c:3]:[c:4]-[C:5](=[O:6])-[O:7]-[C:8]"
    yield (
        _REDUCE,
        nitrile + acyl + arm + ">>[NH2:1]-[CH2:2]-" + retained,
        amine + acyl + arm + ">>[NH0:1]#[CH0:2]-" + retained,
        "Screen mild H2/Raney Ni in alcohol (net two H2), then filter and recover "
        "the free amine. Assume selective nitrile reduction via a surface imine; "
        "check ester survival, azine binding or ring reduction, secondary amine "
        "formation and early cyclization. Keep Boc under neutral conditions. "
        "Check catalyst binding by anilines. The amino ester may be transient.",
        ("COC(=O)c1ccccc1C#N",), ("COC(=O)c1ccccc1CN",),
    )
    # Separate inverses reconstruct the actual alkoxy arm lost as ROH.
    fused = ("[NH;D2;+0:1]1-[CH2;D2;+0:2]-" +
             f"[c;R2;+0;{ring}:3]:[c;R2;+0:4]-[CX3;+0:5]1=[O;D1;+0:6]")
    for name, alkyl, leaving, aryl, lactam in (
        (_METHYL, "C", "[CH3;+0:8]", "c1ccccc1", "O=C1NCc2ccccc21"),
        (_ETHYL, "CC", "[CH2;+0:8]-[CH3;+0:9]", "c1cnccc1", "O=C1NCc2ccncc21"),
    ):
        yield (
            name,
            amine + acyl + leaving + ">>[NH:1]1-[CH2:2]-[c:3]:[c:4]-[C:5]1=[O:6]."
            "[OH:7]-" + leaving,
            fused + ">>[NH2:1]-[CH2:2]-[c:3]:[c:4]-[C:5](=[O:6])O" + alkyl,
            "Warm the dilute free amino ester and remove the alcohol. The amine "
            "attacks the ester carbonyl; proton transfer and collapse of the "
            "tetrahedral intermediate release ROH. Check hydrolysis and "
            "intermolecular aminolysis, including any less nucleophilic anilino site.",
            (alkyl + "OC(=O)" + aryl + "CN",), (lactam, alkyl + "O"),
        )


def _restrictions():
    boc = "C(=O)OC([CH3])([CH3])[CH3]"
    carbonyl = "[C;!$(C(=O)(N)OC([CH3])([CH3])[CH3])]=O"
    nitrogen = f"[N;!$(N{boc});!$([NH](-c)-[CX4])]"
    common = {
        "charged site": "[!+0]",
        # A Boc carbamate is not a second ester acceptor under neutral
        # hydrogenation. Do not generalize this exception to Cbz or imines.
        "competing carbonyl": f"{carbonyl}.{carbonyl}",
        "additional nonaromatic nitrogen": f"{nitrogen}.{nitrogen}",
        "multiple anilines": "c[NH][CX4].c[NH][CX4]",
        "benzylic amine substituent": "c[NH][CX4]c",
        "epoxide or peroxide": "[$([O;r3]),$(OO)]",
        "unsupported element or labile halide": "[!#6;!#7;!#8;!#9]",
    }
    return {
        _REDUCE: {
            **common,
            "competing unsaturation": "C=,#[#6]",
            "benzylic ether or alcohol": "c-[CX4]-O",
            "aromatic NH": "[nH]",
        },
        _METHYL: common,
        _ETHYL: common,
    }
