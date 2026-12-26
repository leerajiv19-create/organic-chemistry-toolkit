"""Oxalate Claisen products: differentiate diketone closure from ester capture."""

_ACYL = ("aryl methyl ketone acylation with dimethyl oxalate",
         "aryl methyl ketone acylation with diethyl oxalate")
_RING = "pyrazole carboxylate from a 2,4-dioxoester"
_HYDRAZIDE = "2,4-dioxoester hydrazinolysis"
_STEPS = (*_ACYL, _RING, _HYDRAZIDE)
_OTHER_SITE = {_RING: _HYDRAZIDE, _HYDRAZIDE: _RING}


def _families():
    # Symmetric oxalates only: the retained ester identifies the lost arm
    # constitutionally. Do not copy isotope labels onto a discarded arm.
    for name, tail, query, leaving in (
        (_ACYL[0], "C", "[CH3;D1]", "[CH3:9]"),
        (_ACYL[1], "CC", "[CH2;D2][CH3;D1]", "[CH2:9]-[CH3:10]"),
    ):
        ester = f"[C;D3;+0;$(C(=O)O{query}):5]"
        yield (
            name,
            "[CH3;D1;+0:1]-[C;D3;+0;$(C-c):2](=[O:3])."
            + ester + "(=[O:6])-[C;D3;+0:4](=[O:7])-[O;D2;+0:8]-"
            + leaving + ">>[C:2](=[O:3])-[CH2:1]-[C:4](=[O:7])-[C:5](=[O:6]).[OH:8]-" + leaving,
            "[C;D3;+0;$(C-c):2](=[O:3])-[CH2;D2:1]-[C;D3:4](=[O:7])-"
            + ester + "(=[O:6])>>[CH3:1]-[C:2](=[O:3]).[C:5](=[O:6])-[C:4](=[O:7])O" + tail,
            "Use matching alkoxide and alcohol, then acidify before adding hydrazine. "
            "The ketone enolate attacks one oxalate carbonyl. Compare self-condensation "
            "and further acylation; the diketo drawing can enolize.",
            ("CC(=O)c1ccccc1", tail + "OC(=O)C(=O)O" + tail),
            (tail + "OC(=O)C(=O)CC(=O)c1ccccc1", "O" + tail),
        )

    # Anchor at the methylene so both orientations of the 1,3-diketone
    # match. The two N-H positions are tautomers, not a regioselectivity call.
    arm = "C(=O)O[$([CH3]),$([CH2][CH3])]"
    center = f"[CH2;D2;$(C(C(=O)c)C(=O){arm}):4]"
    hydrazine = "[NH2;D1;+0:8]-[NH2;D1;+0:9]"
    example = ("CCOC(=O)C(=O)CC(=O)c1ccccc1", "NN")
    yield (
        _RING,
        "[#6:1]-[C:2](=[O:3])-" + center + "-[C:5](=[O:6])-[#6:7]." + hydrazine
        + ">>[*:1]-[c:2]1:[cH:4]:[c:5](-[*:7]):[nH0:8]:[nH:9]:1.[OH2:3].[OH2:6]",
        "[#6:1]-[c:2]1:[cH;$(c(:c-c):c-" + arm + "):4]:[c:5](-[#6:7]):[nH0;D2:8]:[nH:9]:1"
        ">>[*:1]-[C:2](=O)-[CH2:4]-[C:5](=O)-[*:7].[NH2:8]-[NH2:9]",
        "Condense hydrazine with the two ketones in alcohol, then isolate before "
        "further ester substitution. Two waters leave. Compare N-H tautomers and "
        "competing attack at the ester.",
        example, ("CCOC(=O)c1cc(-c2ccccc2)n[nH]1", "O", "O"),
    )
    yield (
        _HYDRAZIDE,
        "[C;D3;+0:1](=[O:2])(-[O;D2;+0:3]-[CH3,CH2;X4:7])-[C:5](=[O:6])-"
        + center + "." + hydrazine
        + ">>[C:1](=[O:2])(-[NH:8]-[NH2:9])-[C:5](=[O:6])-[CH2:4].[OH:3]-[*:7]",
        None,
        "Competing hydrazine substitution at the ester. Show the open hydrazide "
        "and alcohol before any further condensation. Isolation is not assumed.",
        example, ("NNC(=O)C(=O)CC(=O)c1ccccc1", "CCO"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]", "free OH or SH": "[OH,SH]",
        "substitution site": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "nitrile": "C#N", "acyl halide": "C(=O)[Cl,Br]",
    }
    return {
        **{name: {**common, "protic nitrogen": "[nH,NH,NH2]",
                  "additional ketone substrate carbonyl": "c-C(=O)[CH3].C=O"}
           for name in _ACYL},
        **{name: {**common, "additional carbonyl": "C=O.C=O.C=O.C=O",
                  "additional protic nitrogen": "C=O.[nH,NH,NH2]"}
           for name in (_RING, _HYDRAZIDE)},
    }
