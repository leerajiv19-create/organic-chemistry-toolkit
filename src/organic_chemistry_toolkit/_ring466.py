"""Net malonate workup, succinimide formation and cyclic imide reduction."""

_MALONATES = tuple(f"{alkyl} malonate hydrolysis and decarboxylation"
                   for alkyl in ("diethyl", "dimethyl"))
_IMIDE = "succinic anhydride cyclocondensation with a primary amine"
_REDUCTIONS = ("succinimide reduction to pyrrolidine", "glutarimide reduction to piperidine")
_STEPS = (*_MALONATES, _IMIDE, *_REDUCTIONS)


def _families():
    # In RDKit's non-chiral matching mode @ on the input only destroys any
    # configuration at that atom (including isotope-differentiated esters).
    # The enol can reprotonate on either face.
    alpha = "C@;X4;+0;!$(C-[!#6])"
    for name, alkyl in zip(_MALONATES, ("CC", "C")):
        left, right = (("[CH3:10]-[CH2:9]", "[CH2:6]-[CH3:7]") if alkyl == "CC"
                       else ("[CH3:9]", "[CH3:6]"))
        yield (
            name,
            left + "-[O;D2;+0:8]-[C;X3;+0:4](=[O;D1;+0:5])-"
            f"[{alpha};H0,H1:1]-[C;X3;+0:2](=[O;D1;+0:3])-[O;D2;+0:11]-" + right +
            ">>[C:1]-[C:2](=[O:3])O.O=[C:4]=[O:5]." + left + "-[OH:8].[OH:11]-" + right,
            f"[{alpha};H1,H2:1]-[C;X3;+0:2](=[O;D1;+0:3])-[OH;D1;+0]>>"
            f"[C:1](-C(=O)O{alkyl})-[C:2](=[O:3])O{alkyl}",
            "Hydrolyze both esters with excess aqueous hydroxide, acidify, then heat "
            "the diacid. Lose one CO2 and tautomerize without assigning alpha stereo. "
            "Both alkoxy oxygens leave in alcohols. Water supplies two new oxygens "
            "in this net bookkeeping; oxygen exchange and isotope preferences omitted.",
            (alkyl + "OC(=O)C(C)(CC)C(=O)O" + alkyl,),
            ("CCC(C)C(=O)O", "O=C=O", alkyl + "O", alkyl + "O"),
        )

    # Only saturated carbon bridges. Both initial sites of anhydride opening
    # converge on the same two N-acyl bonds upon cyclodehydration.
    bridge = "[C;X4;+0;!$(C-[!#6]):3]-[C;X4;+0;!$(C-[!#6]):4]"
    acyls = "1-[C;X3;+0:1](=[O;D1;+0:2])-" + bridge + "-[C;X3;+0:5]-1=[O;D1;+0:6]"
    anhydride = "[O;D2;+0:7]" + acyls
    amine = "[NH2;D1;+0;$(N-[CX4,c]):8]"
    imide = "[N;D3;+0;$(N-!@[CX4,c]):8]" + acyls
    yield (
        _IMIDE,
        anhydride + "." + amine + ">>[NH0:8]" + acyls + ".[OH2:7]",
        imide + ">>O" + acyls + ".[NH2:8]",
        "Open the anhydride with one equivalent of free primary amine. Heat the "
        "amic acid with water removal to close the imide. The bridge oxygen is "
        "drawn in water before any exchange. Mild opening alone can stop at the amic acid.",
        ("O=C1CCC(=O)O1", "CCN"), ("CCN1C(=O)CCC1=O", "O"),
    )
    nitrogen = "[N;X3;+0;H1,$(N-!@[CX4,c]):8]1-"
    for name, extra, chain in zip(_REDUCTIONS, ("", "-[C;X4;+0;!$(C-[!#6]):9]"), ("CC", "CCC")):
        middle = bridge + extra
        reduced = nitrogen + "[CH2;D2;+0:1]-" + middle + "-[CH2;D2;+0:5]-1"
        oxidized = nitrogen + "[C;X3;+0:1](=O)-" + middle + "-[C;X3;+0:5]-1=O"
        yield (
            name,
            oxidized + ">>" + reduced.replace(nitrogen, "[N:8]1-"),
            reduced + ">>" + oxidized.replace(nitrogen, "[N:8]1-"),
            "Excess LiAlH4 in dry ether, then aqueous workup. Reduce both imide "
            "carbonyls to methylenes, retaining the two C-N bonds. Aluminum-bound "
            "oxygen residues omitted. Check competing ring cleavage and partial reduction.",
            ("CN1C(=O)" + chain + "C1=O",), ("CN1C" + chain + "C1",),
        )


def _restrictions():
    common = {
        "charged site": "[!+0]", "isotopic hydrogen": "[#1;!0*]",
        "additional carbonyl": "C=O.C=O.C=O",
        "free OH or SH": "[OH,SH]", "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]", "acetal": "[CX4]([OX2])[OX2]",
        "reactive sulfur or phosphorus": "[S,P]=O", "nitrile or imine": "[C]=,#N",
        "peroxide": "OO",
    }
    return {
        **{name: {**common, "nitrogen functionality": "[#7]",
                  # A fused aryl methylenedioxy group can survive basic
                  # saponification followed by brief acidification.
                  "acetal": "[CX4;!$([CH2]1Oc2ccccc2O1)]([OX2])[OX2]"} for name in _MALONATES},
        _IMIDE: {**common, "carbonyl on amine": "[NH2].C=O", "additional NH": "[NH,NH2,nH].[NH,NH2,nH]",
                 "amine on anhydride": "[NH,NH2,nH].C(=O)OC(=O)", "aminal or hemiaminal": "N[CX4][O,N,S]"},
        **{name: {**common, "additional nitrogen": "[#7].[#7]", "iodide": "[I]",
                  "aminal or hemiaminal": "N[CX4][O,N,S]"} for name in _REDUCTIONS},
    }
