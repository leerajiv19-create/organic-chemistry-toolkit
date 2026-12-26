"""Single-site oxygenation of a saturated ring fused to benzene."""

_OXIDATION = "aerobic benzylic methylene oxidation in a fused ring"


def _families():
    # Start at either end of an uninterrupted three- to five-methylene
    # bridge. Only edit the chosen carbon; retain the entire fused skeleton.
    sites = []
    for length in (3, 4, 5):
        bridge = "-[CH2;D2;R1]" * (length - 1)
        sites.append(f"$(C1{bridge}-[c;R2]2:[c;R2]-1:[c;R1]:[c;R1]:[c;R1]:[c;R1]:2)")
    ring = ",".join(sites)
    yield (
        _OXIDATION,
        f"[CH2;D2;R1;+0;{ring}:1]>>[CH0:1]=O",
        f"[C;D3;R1;+0;{ring}:1]=[O;D1;+0]>>[CH2:1]",
        "Proposed Co(II)/N-hydroxyphthalimide (NHPI) aerobic oxidation with O2, "
        "then isolate the monoketone. Net CH2 + O2 to C=O + H2O; O2 and water "
        "are implicit. Compare both benzylic sites, alcohol formation and further "
        "oxidation. No site preference or controlled stop is assumed.",
        ("c1ccc2c(c1)CCCC2",), ("O=C1CCCc2ccccc21",),
    )


def _restrictions():
    return {_OXIDATION: {
        "charged site": "[!+0]", "free OH or sulfur": "[OH,#16]",
        "unprotected nitrogen": "[#7;!$(NC(=O)[#6]);!$(N#C)]",
        "additional benzylic side chain": "c-!@[CX4;!H0]",
        "additional unsaturation": "[$(C=C),$(C#C)]",
        "aldehyde or ketone": "[C;!$(C(=O)[!#6])]=O",
        "peroxide": "OO", "acyl halide": "C(=O)[Cl,Br,I]",
        "additional cyclic benzylic site": "c-[CH2;R].c-[CH2;R].c-[CH2;R]",
    }}
