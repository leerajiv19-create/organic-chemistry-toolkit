"""Net conjugate capture of an unsubstituted acrylate by an alcohol."""

_ETHER = "oxa-Michael addition of an alcohol to an acrylate"
_STEPS = (_ETHER,)


def _families():
    ester = "[C;D3;+0:3](=[O;D1:4])-[O;D2;+0:5]-[CX4:6]"
    yield (
        _ETHER,
        "[CH2;D1:1]=[CH;D2:2]-" + ester + ".[OH;D1;+0:7]-[CX4;H1,H2,H3:8]"
        ">>[CH2:1](-[CH2:2]-[C:3](=[O:4])-[O:5]-[C:6])-[OH0:7]-[C:8]",
        "[CH2;R0:1](-[CH2;R0:2]-" + ester + ")-[O;D2;+0:7]-[CX4;H1,H2,H3:8]"
        ">>[CH2:1]=[CH:2]-[C:3](=[O:4])-[O:5]-[C:6].[OH:7]-[C:8]",
        "Base-catalyzed conjugate addition to an acrylate, then neutral workup. "
        "Alkoxide attacks the terminal carbon and protonation gives the saturated "
        "beta-alkoxy ester. Compare transesterification, polymerization and reversal.",
        ("C=CC(=O)OC", "CCO"), ("CCOCCC(=O)OC",),
    )


def _restrictions():
    return {_ETHER: {
        "charged site": "[!+0]", "competing nucleophile": "[NH,NH2,nH,SH]",
        "other alcohol": "[OH].[OH]", "alcohol with carbonyl": "[OH].C=O",
        "additional carbonyl": "C=O.C=O", "additional alkene": "C=C.C=C",
        "epoxide": "[O;r3]", "alkyl halide": "[CX4][Cl,Br,I]",
        "sulfonyl electrophile": "S(=O)(=O)[O,Cl,Br]", "explicit hydrogen": "[#1]",
    }}
