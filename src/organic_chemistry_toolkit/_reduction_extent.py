"""Exhaustive hydride reductions with mapped alcohols."""

_JOINT = "LiAlH4 ester and nitrile reduction"
_CARBAMATE = "LiAlH4 alkyl carbamate reduction"
_DIESTER = "LiAlH4 diester reduction"
_DIAMIDE = "exhaustive LiAlH4 reduction of two amide groups"
_IMIDE = "exhaustive LiAlH4 reduction of a saturated cyclic imide"
_STEPS = (_DIESTER, _JOINT, _CARBAMATE, _DIAMIDE, _IMIDE)


def _families():
    # Limit the leaving arm to methyl/ethyl: a nitrile on the departing
    # arm would otherwise need a different product-fragment assignment.
    alkoxy = "!@[O;D2;+0:{}][CH3,$([CH2][CH3]);X4;+0:{}]"
    arm = alkoxy.format(3, 4)
    workup = "Excess LiAlH4 in dry ether, then aqueous workup. "
    extent = (workup + "Both carbonyl carbons become methylene groups. Allow for "
              "hydride consumed by N-H. Compare partial reduction and C-N cleavage. "
              "Carbonyl oxygens go to inorganic workup products omitted here.")
    yield (
        _DIAMIDE,
        "([CX3;$(C-[#6]):1](=O)-[NX3;!$(N-C(=O)-N):2]."
        "[CX3;$(C-[#6]):3](=O)-[NX3;!$(N-C(=O)-N):4])"
        ">>([CH2:1]-[N:2].[CH2:3]-[N:4])",
        None, extent, ("CNC(=O)CCC(=O)N(C)C",), ("CNCCCCN(C)C",),
    )
    yield (
        _IMIDE,
        "[CX3;r5,r6;$(C-[CX4]):1](=O)-@[NX3;r5,r6:2]-@[CX3;r5,r6;$(C-[CX4]):3]=O"
        ">>[CH2:1]-[N:2]-[CH2:3]",
        None, extent + "Ring retention is conditional; check opening of the imide.",
        ("CN1C(=O)CCC1=O",), ("CN1CCCC1",),
    )
    # Neither terminal arm can carry the second ester. Group both acyl
    # ends in one product and release each arm separately.
    second_arm = alkoxy.format(7, 8)
    yield (
        _DIESTER,
        "([CX3;+0;$(C-[#6]):1](=[O:2])" + arm + "."
        "[CX3;+0;$(C-[#6]):5](=[O:6])" + second_arm + ")"
        ">>([CH2:1][OH:2].[CH2:5][OH:6]).[OH:3][C:4].[OH:7][C:8]",
        None,
        workup + "Reduce both methyl or ethyl esters of one dicarboxylate to a diol. "
        "Recover one alcohol from each alkoxy arm, even when identical.",
        ("COC(=O)CCC(=O)OCC",), ("OCCCCO", "CO", "CCO"),
    )
    yield (
        _JOINT,
        "([CX3;+0;$(C-[#6]):1](=[O:2])" + arm + ".[CX2;+0;$(C-[#6]):5]#[NX1;+0:6])"
        ">>([CH2:1][OH:2].[CH2:5][NH2:6]).[OH:3][C:4]",
        None,
        workup + "Reduce one methyl or ethyl ester and one nitrile together. "
        "Retain both carbons in the amino alcohol; recover the alkoxy arm as alcohol.",
        ("COC(=O)CCC#N",), ("NCCCCO", "CO"),
    )
    yield (
        _CARBAMATE,
        "[CX4:5][NH;D2;+0:1][CX3:2](=O)" + arm + ">>[C:5][NH:1][CH3:2].[OH:3][C:4]",
        None,
        workup + "Methyl or ethyl N-alkyl carbamate to secondary amine. "
        "Carbonyl carbon becomes N-methyl. Recover the alcohol; aluminium salts omitted. "
        "Allow for hydride consumed by N-H and free alcohol.",
        ("CCOC(=O)NCCO",), ("CNCCO", "CCO"),
    )


def _restrictions():
    shared = {
        "additional carbonyl": "C=O.C=O", "additional nitrogen": "[#7].[#7]",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide": "[O;r3]", "peroxide": "OO",
        "charged site": "[!+0]", "unsupported element": "[!#6;!#7;!#8;!#9;!Cl;!Br]",
    }
    both = {
        "additional carbonyl": "C=O.C=O.C=O", "other reducible site": "[$(C#N),$(C=N),$(N=O)]",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide": "[O;r3]", "peroxide": "OO",
        "heteroatom on nitrogen": "N-[!#6]", "charged site": "[!+0]",
        "unsupported element": "[!#6;!#7;!#8;!#9;!Cl;!Br]", "conjugated alkene": "C=C-C=O",
    }
    return {
        _DIAMIDE: both.copy(),
        _IMIDE: both.copy(),
        _DIESTER: {
            "additional oxygen": "[#8].[#8].[#8].[#8].[#8]",
            "unsupported element": "[!#6;!#8;!#9;!Cl;!Br]",
            "alkyl halide": "[CX4][Cl,Br,I]", "charged site": "[!+0]",
            "conjugated or adjacent carbonyl": "O=C-C=,#[#6,#8]",
        },
        _JOINT: {**shared, "additional oxygen": "[#8].[#8].[#8]"},
        _CARBAMATE: {**shared, "multiple hydroxyls": "[OH].[OH]"},
    }
