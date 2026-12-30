"""Net Claisen–Schmidt condensation, without an alkene geometry claim."""

_CONDENSE = "crossed aldol condensation of an aryl methyl ketone and aromatic aldehyde"


def _families():
    ketone = "[c;+0:1]-[C;D3;+0:2](=[O;D1;+0:3])-"
    aldehyde = "[CH;D2;+0:5](=[O;D1;+0:6])-[c;+0:7]"
    yield (
        _CONDENSE,
        ketone + "[CH3;D1;+0:4]." + aldehyde
        + ">>[c:1]-[C:2](=[O:3])-[CH:4]=[CH:5]-[c:7].[OH2:6]",
        ketone + "[CH;D2;+0:4]=!@[CH;D2;+0:5]-[c;+0:7]"
        + ">>[c:1]-[C:2](=[O:3])-[CH3:4].[CH:5](=O)-[c:7]",
        "Dilute hydroxide in aqueous ethanol, then neutralize. The methyl ketone "
        "enolate adds to the aromatic aldehyde before dehydration. Formal water "
        "mapping neglects oxygen exchange. Check ketone self-condensation, "
        "Cannizzaro reaction, imine formation with anilines and cyclization "
        "of ortho-hydroxy enones. No E/Z assignment.",
        ("CC(=O)c1ccccc1", "O=Cc1ccccc1"), ("O=C(C=Cc1ccccc1)c1ccccc1", "O"),
    )


def _restrictions():
    return {_CONDENSE: {
        "additional carbonyl": "[#6]=O.[#6]=O",
        "alkyl amine": "[CX4]-[NH,NH2]", "thiol": "[SH]",
        "activated methylene": "[CH2]([C]#N)[C]#N",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide": "[O;r3]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
        "charged atom other than nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "explicit hydrogen": "[#1]",
    }}
