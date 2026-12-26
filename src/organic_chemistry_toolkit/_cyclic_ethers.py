"""Displace an unhindered cyclic secondary sulfonate with a phenoxide."""

_GROUPS = (("mesylate", "S(=O)(=O)[CH3]"),
           ("tosylate", "S(=O)(=O)c1[cH][cH]c([CH3])[cH][cH]1"))
_STEPS = tuple(f"phenol substitution of a cyclic secondary {label}" for label, _ in _GROUPS)


def _families():
    # Both ring neighbors must be methylenes. Single-ring membership
    # excludes bridgeheads and fused centers. Implicit neighbors keep their
    # order when the leaving oxygen is replaced by the incoming oxygen.
    site = ";R1;r5,r6,r7;+0;$(C([CH2;R1])[CH2;R1]):1]"
    for name, (_, tail) in zip(_STEPS, _GROUPS):
        donor = "O" + tail.replace("[cH]", "c").replace("[CH3]", "C")
        yield (
            name,
            "[C@H" + site + "-[O;D2;+0;$(O" + tail + "):2].[OH;D1;+0:3]-[c;+0:4]"
            ">>[C@@H:1]-[OH0:3]-[c:4].[OH:2]",
            "[C@@H" + site + "-!@[O;D2;+0:3]-[c;+0:4]"
            ">>[C@H:1]" + donor + ".[OH:3]-[c:4]",
            "Generate phenoxide with carbonate in a dry polar aprotic solvent. "
            "Backside substitution inverts the reacting carbon. Check E2 and "
            "ring conformation; substitution is not necessarily favored. "
            "The sulfonic acid represents the acid equivalent trapped by base.",
            ("C2CCC(" + donor + ")C2", "Oc1ccccc1"), ("c1ccc(OC2CCCC2)cc1", donor),
        )


def _restrictions():
    return {name: {
        "multiple hydroxyl groups": "[OH].[OH]",
        "tethered nucleophile": "[OH].OS(=O)(=O)[#6]",
        "multiple sulfonates": "[O;D2]S(=O)(=O)[#6].[O;D2]S(=O)(=O)[#6]",
        "additional nucleophile": "[NH,NH2,nH,n,SH,$([NX3;+0;!$(NC=O)]),$([SX2])]",
        "charged site": "[!+0]",
        "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "additional alkene": "C=C",
        "neighboring carbonyl": "[CX3](=O)[CH2][CH]OS(=O)(=O)",
    } for name in _STEPS}
