"""Net substitution candidates with explicit aromatic partners."""

_ALCOHOL = "activated bromoazine substitution with an alcohol"
_SULFOXIDE = "methylsulfinyl azine substitution with a primary arylamine"
_AZOLE = "chloroazole substitution with a secondary dialkylamine"
_NITRATION = "aromatic nitration with explicit nitric acid"
_STEPS = (_ALCOHOL, _SULFOXIDE, _AZOLE, _NITRATION)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION, _AZINE_SITES

    yield (
        _NITRATION,
        "[cH;$(c1ccccc1):1].[N+;D3:2](=[O:3])(-[O-:4])-[OH;D1:5]"
        ">>[cH0:1]-[N+:2](=[O:3])-[O-:4].[OH2:5]",
        "[c;$(c1ccccc1):1]-[N+:2](=[O:3])-[O-:4]"
        ">>[cH:1].[N+:2](=[O:3])(-[O-:4])O",
        "Nitric acid with sulfuric acid, controlled mononitration. Compare "
        "ring positions and further nitration. The nitric acid OH is drawn "
        "as water; formal atom tracking does not account for oxygen exchange.",
        ("c1ccccc1", "O=[N+]([O-])O"), ("O=[N+]([O-])c1ccccc1", "O"),
    )

    site = _activated_ipso(*_AZINE_ACTIVATION)
    yield (
        _ALCOHOL,
        site + "-[Br;D1;+0:2].[OH;D1;+0:3]-[CX4;!H0;+0:4]"
        ">>[c:1]-[OH0:3]-[C:4].[BrH:2]",
        site + "-!@[O;D2;+0:3]-[CX4;!H0;+0:4]>>[c:1]Br.[OH:3]-[C:4]",
        "Form the alkoxide from a primary or secondary alcohol, then add the "
        "activated bromoazine. HBr denotes acid before base capture. Compare "
        "other activated sites and further substitution; no site preference.",
        ("Brc1ccncc1", "CCO"), ("CCOc1ccncc1", "Br"),
    )
    azine = _activated_ipso(*_AZINE_SITES)
    yield (
        _SULFOXIDE,
        azine + "-[S;D3;+0:2](=[O;D1;+0:5])-[CH3:6].[NH2;D1;+0:3]-[c;+0:4]"
        ">>[c:1]-[NH:3]-[c:4].[S:2](-[OH:5])-[CH3:6]",
        azine + "-!@[NH;D2;+0:3]-!@[c;+0:4]>>[c:1]S(=O)C.[NH2:3]-[c:4]",
        "Primary arylamine and base, warming as needed. Attack at the azine "
        "carbon, not sulfur. CH3SOH represents a formal protonated leaving "
        "fragment, not a stable isolated product. Inverse leaves sulfur stereo open.",
        ("CS(=O)c1ncccn1", "Nc1ccccc1"), ("c1ccc(Nc2ncccn2)cc1", "CSO"),
    )
    # Require a five-membered N-rich ring, with nitrogen on both sides
    # of the ipso carbon. N-H substrates are excluded below.
    azole = "[c;r5;+0;$(c1nn[c,n]n1):1]"
    yield (
        _AZOLE,
        azole + "-[Cl;D1;+0:2].[NH;D2;+0;$(N([CX4])[CX4]):3]"
        ">>[c:1]-[NH0:3].[ClH:2]",
        azole + "-!@[N;D3;+0;$(N([CX4])[CX4]):3]>>[c:1]Cl.[NH:3]",
        "Free secondary dialkylamine with base. Net chloride displacement "
        "on an N-substituted triazole or tetrazole. HCl before neutralization. "
        "Check competing sites and ring stability.",
        ("Cn1nc(Cl)nc1", "CNC"), ("Cn1nc(N(C)C)nc1", "Cl"),
    )


def _restrictions():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    site = _activated_ipso(*_AZINE_ACTIVATION)
    common = {
        "alkyl halide": "[CX4][Cl,Br,I]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "epoxide": "[O;r3]",
        "thiol or thiolate": "[SH,S-]",
        "protic heteroarene": "[nH]",
        "free acid": "[C,S,P](=O)[OH]",
        "aldehyde or ketone": "[$([CH]=O),$(C(=O)([#6])[#6])]",
        "Michael acceptor": "C=CC(=O)",
    }
    amine = "[NX3;!H0;+0;!$(N[C,S,P]=[O,S])]"
    amination = {**common, "competing hydroxyl": "[OH]",
                  "multiple free amines": amine + "." + amine,
                  "activated azine halide": site + "-[F,Cl,Br,I]"}
    return {
        _NITRATION: {
            "unsaturated side chain": "C=C", "alkyne": "C#C",
            "free alcohol or phenol": "[#6][OH]",
            "neutral nitrogen or heteroaromatic nitrogen": "[$([N;+0]),n]",
            "sulfur functionality": "[#16]", "epoxide": "[O;r3]",
            "acetal": "[CX4]([OX2])[OX2]", "aldehyde": "[CH]=O",
            "pre-existing nitro group": "[#6][N+](=O)[O-]",
            "acid halide": "C(=O)[F,Cl,Br,I]",
        },
        _ALCOHOL: {**common, "multiple hydroxyls": "[OH].[OH]", "free amine": amine,
                   "ester exchange": "C(=O)O[#6]", "hydroxy electrophile": "[OH]." + site + "-Br",
                   "competing activated halide": site + "-[F,Cl,I]"},
        _SULFOXIDE: {**amination, "amine on sulfoxide": amine + ".cS(=O)C",
                     "competing methylsulfone": site + "-S(=O)(=O)C"},
        _AZOLE: {**amination, "amine on chloroazole": amine + ".[c;r5]Cl",
                 "other haloazole": "[c;r5][F,Br,I]"},
    }
