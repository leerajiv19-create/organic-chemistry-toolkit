"""Net addition of a primary aminoazine to an arylsulfonyl isocyanate."""

_CAPTURE = "aminoazine addition to an arylsulfonyl isocyanate"
_STEPS = (_CAPTURE,)


def _families():
    azine = "[c;r6;$(c1:n:c:*:c:n:1):1]-"
    sulfonyl = "-[S;D4;+0;$(S(=O)(=O)-c):6]"
    feeds = azine + "[NH2;D1;+0:2].[O:4]=[C;D2:3]=[N;D2;+0:5]" + sulfonyl
    joined = azine + "[NH;D2;+0:2]-!@[C;D3:3](=[O:4])-[NH;D2;+0:5]" + sulfonyl
    yield (
        _CAPTURE,
        feeds + ">>[c:1]-[NH:2]-[C:3](=[O:4])-[NH:5]-[S:6]",
        joined + ">>[c:1]-[NH2:2].[O:4]=[C:3]=[NH0:5]-[S:6]",
        "Combine the free aminoazine with one equivalent of arylsulfonyl "
        "isocyanate under dry, aprotic conditions. The exocyclic nitrogen "
        "adds at the isocyanate carbon; net proton transfer gives the "
        "sulfonylurea. Check ring nitrogen competition, hydrolysis and "
        "further addition. No site preference assigned.",
        ("Nc1ncccn1", "O=C=NS(=O)(=O)c1ccccc1"),
        ("O=C(Nc1ncccn1)NS(=O)(=O)c1ccccc1",),
    )


def _restrictions():
    return {_CAPTURE: {
        "charged atom": "[!+0]", "explicit hydrogen": "[#1]",
        "protic competitor": "[OH,SH,nH,NH]", "multiple amino sites": "[NH2].[NH2]",
        "amine on donor": "[NH2].N=C=O", "multiple isocyanates": "N=C=O.N=C=O",
        "other heterocumulene": "N=C=[N,S]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide": "[O;r3]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "anhydride": "C(=O)OC=O", "activated alkene": "C=C-C=O",
    }}
