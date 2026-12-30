"""Conditional alcohol acetylation retaining an adjacent carboxylic acid."""

_ACETYL = "alpha-hydroxy acid O-acetylation with acetic anhydride"
_STEPS = (_ACETYL,)


def _families():
    site = "[CX4;H1,H2;+0;$(C-C(=O)[OH]);!$(C(-O)-[!#6;!#1]):1]-"
    acetyl = "[C:3](=[O:4])-[CH3:5]"
    yield (
        _ACETYL,
        site + "[OH;D1:2].[O;D2;+0:6](" + acetyl + ")-[C:7](=[O:8])-[CH3:9]"
        ">>[C:1]-[OH0:2]-" + acetyl + ".[OH:6]-[C:7](=[O:8])-[CH3:9]",
        site + "[O;D2:2]-!@" + acetyl + ">>[C:1]-[OH:2].[C:3](=[O:4])(-[CH3:5])OC(=O)C",
        "Acetic anhydride with mild base, then brief aqueous workup. Model "
        "acetylation of the alcohol with retention of the alpha C–O bond. "
        "Check competing mixed anhydride formation, oligomerization and "
        "hydrolysis of the desired ester. Acid shown after workup. No preference.",
        ("C[C@H](O)C(=O)O", "CC(=O)OC(C)=O"),
        ("C[C@H](OC(C)=O)C(=O)O", "CC(=O)O"),
    )


def _restrictions():
    return {_ACETYL: {
        "charge": "[!+0]", "explicit hydrogen": "[#1]",
        "other hydroxyl": "[OH].[OH].[OH]", "other acid": "C(=O)[OH].C(=O)[OH]",
        "competing nitrogen": "[#7;!$([NH](-[CX4])-C(=O)O[CX4])]",
        "reactive sulfur": "[SH,SX2]", "epoxide": "[O;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "alkyl halide": "[CX4][Cl,Br,I]", "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "peroxide": "OO", "anhydride on substrate": "[OH].C(=O)OC(=O)",
    }}
