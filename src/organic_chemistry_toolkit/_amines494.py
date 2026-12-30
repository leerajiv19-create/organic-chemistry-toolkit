"""Conditional mono-Boc transfers to competing sites and lactam nitrogens."""

_MIXED = "mono-Boc transfer to an alkylamine with an aniline or phenol"
_LACTAM = "N-Boc protection of a lactam with Boc2O"
_SECONDARY = "mono-Boc protection of a secondary alkylamine and a primary amine"
_STEPS = (_MIXED, _LACTAM, _SECONDARY)
_DONOR = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"


def _families():
    # Either carbonyl can transfer. Keep the bridging oxygen on CO2.
    tert = "[CX4;$(C([CH3])([CH3])[CH3])"
    arm = "[C:4](=[O:5])[O:6]" + tert + ":7]"
    donor = "[C:4]([O:11][C:12](=[O:13])[O:14]" + tert + ":15])(=[O:5])[O:6]" + tert + ":7]"
    retained = "[C:4](=[O:5])[O:6][C:7]"
    residues = ".[O:11]=[C:12]=[O:13].[OH:14][C:15]"
    recover = ".CC(C)(C)OC(=O)O" + retained
    # Group the two sites on one substrate; either one can be map 1.
    # Map 1 alone changes its hydrogen count, including for 15N and 18O.
    free = "[$([NH2]-[CX4]),$([NH2]-c),$([OH]-c);D1;+0"
    paired = "(" + free + ":1]." + free + ":2])"
    masked = "[$([NH]-[CX4]),$([NH]-c),$([OH0]-c);D2;+0:1]"
    yield (
        _MIXED, paired + "." + donor + ">>([*:1]-" + retained + ".[*:2])" + residues,
        "(" + masked + "-!@" + arm + "." + free + ":2])>>([*:1].[*:2])" + recover,
        "Limiting Boc2O with mild base. Compare the primary alkylamine with the "
        "aniline or phenol on the same molecule. Phenoxide formation can favor O "
        "capture. Check additional protection and isolate the desired mono-adduct. "
        "No exclusive site or ratio assigned.",
        ("NCCc1ccc(O)cc1", _DONOR),
        ("CC(C)(C)OC(=O)NCCc1ccc(O)cc1", "CC(C)(C)O", "O=C=O"),
    )
    # One primary N (alkyl or aryl) and one secondary dialkyl N.
    # Matching either orientation keeps both products in one competition set.
    amine = "[N;+0;$([NH2]-[CX4,c]),$([NH](-[CX4])-[CX4])"
    bound = "[N;+0;$([NH]-[CX4,c]),$([NH0](-[CX4])-[CX4]):1]"
    yield (
        _SECONDARY,
        f"({amine}:1].{amine}:2]).{donor}>>([N:1]-{retained}.[N:2])" + residues,
        f"({bound}-!@{arm}.{amine}:2])>>([N:1].[N:2])" + recover,
        "Limiting Boc2O and mild base. Compare both nitrogens; protonation and "
        "steric access can change the competition. Check bis-protection and "
        "isolate the desired mono-adduct. No site preference assigned.",
        ("CNCc1ccc(N)cc1", _DONOR),
        ("CC(C)(C)OC(=O)N(C)Cc1ccc(N)cc1", "CC(C)(C)O", "O=C=O"),
    )
    lactam = "$(N(-@[CX4])-@C(=O)-@[CX4]);R1;r5,r6,r7"
    yield (
        _LACTAM,
        "[NH;D2;+0;" + lactam + ":1]." + donor + ">>[NH0:1]-" + retained + residues,
        "[NH0;D3;+0;" + lactam + ":1]-!@" + arm + ">>[NH:1]" + recover,
        "Boc2O with an acyl-transfer catalyst and base for an NH lactam. "
        "Check competing O-acylation, enolization and opening of the activated "
        "lactam during workup.",
        ("O=C1CCCN1", _DONOR), ("CC(C)(C)OC(=O)N1CCCC1=O", "CC(C)(C)O", "O=C=O"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "isotopic hydrogen": "[#1;!0*]", "thiol": "[SH]",
        "alkyl halide": "[CX4][Cl,Br,I]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "epoxide or peroxide": "[$([O;r3]),$(OO)]", "aldehyde or ketone": "[CX3;!$(C-[!#6])]=O",
        "Michael acceptor": "C=C-C=O", "isocyanate": "N=C=O",
    }
    alkyl = "[NH2;$(N-[CX4])]"
    aryl = "[$([NH2]-c),$([OH]-c)]"
    return {
        _SECONDARY: {**common, "two primary sites": "[NH2].[NH2]",
                     "two secondary sites": "[NH].[NH]",
                     "additional nucleophile": "[OH,nH]", "aminal": "N-[CX4]-N",
                     "explicit hydrogen": "[#1]"},
        _MIXED: {**common, "two alkylamines": alkyl + "." + alkyl,
                 "two aromatic sites": aryl + "." + aryl,
                 "additional nucleophile": "[NH,nH,$([OH;!$(O-c)]),$([NH2;!$(N-[CX4,c])])]"},
        _LACTAM: {**common, "additional NH": "[NH].[NH]",
                  "other protic group": "[OH,NH2,nH]", "additional amide": "NC=O.NC=O"},
    }
