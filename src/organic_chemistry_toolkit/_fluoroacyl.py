"""Net indole C3 acyl transfer and a separate haloform-type cleavage."""

_STEPS = (
    "N-alkylindole C3 trifluoroacetylation with trifluoroacetic anhydride",
    "base hydrolysis of an aryl trifluoromethyl ketone",
)


def _families():
    # Root the fused-ring walk at C3. Edit only this atom on the indole.
    site = "$(c1:[c;R1]:[nH0;D3;R1](-!@[CX4]):[c;R2]2:c:c:c:c:[c;R2]:2:1)"
    free = f"[cH;D2;R1;+0;{site}:1]"
    bound = f"[cH0;D3;R1;+0;{site}:1]"
    # Keep each CF3 intact (including isotope labels) without enumerating
    # permutations of its fluorines. Either anhydride arm may transfer.
    acyl = "[CX3;+0:2](=[O;D1;+0:3])-[CX4;+0;$(C(F)(F)F):4]"
    other = "[CX3;+0:6](=[O;D1;+0:7])-[CX4;+0;$(C(F)(F)F):8]"
    ketone = "Cn1cc(C(=O)C(F)(F)F)c2ccccc21"
    yield (
        _STEPS[0],
        free + ".[O;D2;+0:5](-" + other + ")-" + acyl +
        ">>[cH0:1]-[C:2](=[O:3])-[C:4].[OH:5]-[C:6](=[O:7])-[C:8]",
        bound + "-!@" + acyl + ">>[cH:1].[C:2](=[O:3])(-[C:4])OC(=O)C(F)(F)F",
        "Assume one equivalent of trifluoroacetic anhydride in cold dry "
        "dichloromethane. C3 attacks an acyl carbon; trifluoroacetate loss "
        "and deprotonation restore aromaticity. Isolate the ketone before "
        "base treatment. Check acid sensitivity and competing ring sites; "
        "only the net C3 candidate is modeled.",
        ("Cn1ccc2ccccc21", "O=C(OC(=O)C(F)(F)F)C(F)(F)F"),
        (ketone, "O=C(O)C(F)(F)F"),
    )
    yield (
        _STEPS[1],
        "[c;+0:1]-!@" + acyl + ">>[c:1]-[C:2](=[O:3])O.[CH:4]",
        "[c;+0:1]-!@[CX3;+0:2](=[O;D1;+0:3])-[0OH;D1;+0]"
        ">>[c:1]-[C:2](=[O:3])C(F)(F)F",
        "Heat with aqueous NaOH, then acidify the carboxylate. Hydroxide "
        "addition and collapse cleave the acyl-CF3 bond; protonation gives "
        "fluoroform. Net water uptake; the carbonyl O map is formal, since "
        "hydration and workup can scramble oxygen labels. Check competing "
        "hydrolysis and decarboxylation.",
        (ketone,), ("Cn1cc(C(=O)O)c2ccccc21", "FC(F)F"),
    )


def _restrictions():
    common = {
        "charged group": "[!+0]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide or peroxide": "[$([O;r3]),$(O-O)]",
        "sulfur": "[#16]",
    }
    return {
        _STEPS[0]: {
            **common,
            "other nitrogen": "[N,nH,nD2]",
            "multiple ring nitrogens": "n.n",
            "carbonyl on indole substrate": "n.C=O",
            "protic or aromatic oxygen": "[OH,o]",
            "acid-sensitive acetal": "[CX4]([O])[O]",
            "nonaromatic unsaturation": "C=,#C",
        },
        _STEPS[1]: {
            **common,
            "additional carbonyl": "C=O.C=O",
            "hydrolyzable nitrile": "C#N",
        },
    }
