"""Temporary O-phenyl carbamates of saturated cyclic amines."""

_MASK = "cyclic amine N-demethylation with phenyl chloroformate"
_FREE = "cyclic amine O-phenyl carbamate hydrolysis"
_STEPS = (_MASK, _FREE)


def _families():
    ring = "X3;+0;$(N(@[CX4])@[CX4]);r5,r6,r7"
    nitrogen = f"[NH0;{ring}:1]"
    amine = f"[NH;{ring}:1]"
    phenyl = "[O;D2;+0:5]-[c;$(c1[cH][cH][cH][cH][cH]1):6]"
    arm = "[C;D3;+0:3](=[O;D1;+0:4])-" + phenyl
    masked = "O=C(Oc1ccccc1)N1CCCCC1"
    yield (
        _MASK,
        nitrogen + "-!@[CH3:2].[Cl;D1;+0:7]-" + arm +
        ">>[N:1]-[C:3](=[O:4])-[O:5]-[c:6].[CH3:2]-[Cl:7]",
        nitrogen + "-!@" + arm + ">>[N:1]C.Cl-[C:3](=[O:4])-[O:5]-[c:6]",
        "Phenyl chloroformate traps the tertiary amine. Chloride cleavage at methyl gives "
        "chloromethane and the O-phenyl carbamate, not the free amine. Check ring opening "
        "and isolate before hydrolysis.",
        ("CN1CCCCC1", "O=C(Cl)Oc1ccccc1"), (masked, "CCl"),
    )
    yield (
        _FREE,
        nitrogen + "-!@" + arm + ">>[NH:1].[OH:5]-[c:6].[O:4]=[C:3]=O",
        amine + ">>[NH0:1]C(=O)Oc1ccccc1",
        "Warm with aqueous base, then work up to the free amine. Phenol and CO2 show the "
        "neutral net products after hydrolysis and decarboxylation; water supplies oxygen.",
        (masked,), ("N1CCCCC1", "Oc1ccccc1", "O=C=O"),
    )


def _restrictions():
    common = {"charge": "[!+0]", "additional nitrogen": "[#7].[#7]",
              "alkyl halide": "[CX4][Cl,Br,I]", "epoxide": "[O;r3]",
              "reactive sulfur": "[SH,SX2]", "sulfonyl halide": "S(=O)(=O)[Cl,Br,I]",
              "isotope hydrogen": "[#1;!0*]"}
    return {
        _MASK: {**common, "other nucleophile": "[OH]", "activated ring cleavage": "N@[CX4]-[c,$(C=C)]",
                "acyl halide on amine": "N.C(=O)[Cl,Br,I]", "strained amine": "[N;r3,r4]"},
        _FREE: {**common, "other carbonyl": "C=O.C=O", "base labile sulfonate": "COS(=O)=O"},
    }
