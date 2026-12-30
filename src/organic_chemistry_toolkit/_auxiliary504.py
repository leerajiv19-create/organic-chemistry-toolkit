"""Net alcoholysis of the external acyl group of an oxazolidinone."""

_METHANOL = "N-acyl oxazolidinone methanolysis"
_ETHANOL = "N-acyl oxazolidinone ethanolysis"
_STEPS = (_METHANOL, _ETHANOL)


def _families():
    # Match substituents recursively: neither side's stereocenters are edited.
    ring = "$(N1-[CX4]-[CX4]-[O;D2]-[C;D3]-1=[O;D1])"
    substrate = f"[C;D3;$(C-[#6]):1](=[O;D1:2])-!@[NH0;D3;{ring}:3]"
    arm = "CC[C@H](C)C(=O)"
    auxiliary = "N1C(=O)OC[C@@H]1Cc1ccccc1"
    for name, alkyl, carbon in (
        (_METHANOL, "C", "[CH3;D1]"),
        (_ETHANOL, "CC", "[CH2;D2]-[CH3;D1]"),
    ):
        yield (
            name,
            substrate + f".[OH;D1;$(O-{carbon}):4]>>[C:1](=[O:2])-[OH0:4].[NH:3]",
            None,  # An ester alone gives no identity or configuration for the lost arm.
            "Use excess dry alcohol and its matching alkoxide at low temperature, "
            "then promptly quench. Model substitution at the external acyl carbon "
            "only: alcohol O becomes ester alkoxy O and the intact auxiliary regains NH. "
            "Assume no oxygen exchange or epimerization. Check for enolization, "
            "ring opening and incomplete cleavage; no selectivity ranking.",
            (arm + auxiliary, alkyl + "O"), (arm + "O" + alkyl, auxiliary),
        )


def _restrictions():
    common = {
        "charged site": "[!+0]",
        "explicit hydrogen": "[#1]",
        "additional carbonyl": "C=O.C=O.C=O",
        "additional nitrogen": "[#7].[#7]",
        "substrate hydroxyl": "N.[OH]",
        "other reactive element": "[!#6;!#7;!#8;!#9;!#17;!#35;!#53]",
        "alkyl leaving group": "[CX4][Cl,Br,I]",
        "strained ether or peroxide": "[$([O;r3]),$(OO)]",
        "conjugate acceptor": "[$(C=C-C=O),$(C#C-C=O)]",
        "activated haloarene": "[$(O=C-c:c-[F,Cl,Br,I]),$(O=C-c:c:c:c-[F,Cl,Br,I])]",
    }
    return {name: common.copy() for name in _STEPS}
