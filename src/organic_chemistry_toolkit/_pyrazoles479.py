"""N-substituted pyrazoles from acyclic 1,3-diketones."""

_DIKETONE = "pyrazole formation from a 1,3-diketone and a monosubstituted hydrazine"
_C4 = "C4-substituted " + _DIKETONE
_STEPS = (_DIKETONE, _C4)


def _families():
    # Both carbonyl ends have identical queries: exchanging them enumerates
    # both C3/C5 assignments. The N substituent fixes N1 in either product.
    for name, feed, target in (
        (_DIKETONE, "CC(=O)CC(C)=O", "Cc1cc(C)n(-c2ccccc2)n1"),
        (_C4, "CC(=O)C(CC)C(C)=O", "CCc1c(C)nn(-c2ccccc2)c1C"),
    ):
        h = 1 if name == _C4 else 2
        query = "(-[#6:10])" if name == _C4 else ""
        branch = "(-[*:10])" if name == _C4 else ""
        yield (
            name,
            f"[#6:1]-[C;R0:2](=[O:3])-[CH{h};R0;+0:4]{query}-[C;R0:5](=[O:6])-[#6:7]."
            "[NH2;D1;+0:8]-[NH;D2;+0;$(N-[CX4,c]):9]"
            f">>[*:1]-[c:2]1:[cH{h-1}:4]{branch}"
            ":[c:5](-[*:7]):[nH0:9]:[nH0:8]:1.[OH2:3].[OH2:6]",
            f"[#6:1]-[c;R1:2]1:[cH{h-1};R1:4]{query}:[c;R1:5](-[#6:7]):"
            "[nH0;D3;R1;+0;$(n-!@[CX4,c]):9]:[nH0;D2;R1;+0:8]:1"
            f">>[*:1]-[C:2](=O)-[CH{h}:4]{branch}"
            "-[C:5](=O)-[*:7].[NH2:8]-[NH:9]",
            "Warm the free monosubstituted hydrazine and diketone in ethanol. "
            "Net hydrazone formation and cyclodehydration release two waters. "
            "The central carbon becomes planar C4. Compare both carbonyl sites "
            "and incomplete condensation; no regioisomer preference assigned.",
            (feed, "NNc1ccccc1"), (target, "O", "O"),
        )


def _restrictions():
    return {name: {
        "charge outside nitro group": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "additional carbonyl": "C=O.C=O.C=O",
        "carbonyl on hydrazine": "NN.C=O",
        "additional hydrazine": "NN.NN",
        "competing beta-ketonitrile": "C(=O)[CX4]C#N",
        "competing amine": "[NH,NH2;!$(NN);!$(NS(=O)=O);!$(N(c)c)]",
        "activated alkene": "C=C-C=O",
    } for name in _STEPS}
