"""Net substitution by nitrogen partners at activated aromatic chlorides."""

_AMIDE = "activated chloroazine substitution with a primary carboxamide"
_SULFONAMIDE = "activated chloroazine substitution with a primary sulfonamide"
_THIAZOLE = "2-chlorothiazole substitution with a primary arylamine"
_QUINOLONE = "7-chloroquinolone acid substitution with a cyclic secondary amine"
_STEPS = (_AMIDE, _SULFONAMIDE, _THIAZOLE, _QUINOLONE)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    azine = _activated_ipso(*_AZINE_SITES)
    thiazole = "[c;R1;+0;$(c1[nH0;D2]ccs1):1]"
    for name, site, arm, conditions, substrate, donor, goal in (
        (_AMIDE, azine, "C(=O)-[#6]",
         "Generate the amidate under dry basic conditions. Compare O-arylation, "
         "deprotonation of other amides, competing enolization and substitution of "
         "activated halides outside the azine ring.",
         "Clc1ncccn1", "CC(=O)N", "CC(=O)Nc1ncccn1"),
        (_SULFONAMIDE, azine, "S(=O)(=O)-[#6]",
         "Use base to form the sulfonamide anion in a polar aprotic medium. "
         "Compare further N-arylation and competing O attack.",
         "Clc1ncccn1", "CS(=O)(=O)N", "CS(=O)(=O)Nc1ncccn1"),
        (_THIAZOLE, thiazole, "c",
         "Use free arylamine with base in a polar medium. Model C2 capture "
         "between ring N and S. Check attack by ring nitrogens of aminoazines "
         "and quaternization of tertiary amines.",
         "Clc1nccs1", "Nc1ccccc1", "c1ccc(Nc2nccs2)cc1"),
    ):
        yield (
            name,
            site + f"-[Cl:2].[NH2;D1;+0;$(N-{arm}):3]>>[c:1]-[NH:3].[ClH:2]",
            site + f"-!@[NH;D2;+0;$(N-{arm}):3]>>[c:1]Cl.[NH2:3]",
            conditions + " Limit electrophile. Compare all activated sites and "
            "repeated substitution. HCl denotes acid trapped by base. No site ranking.",
            (substrate, donor), (goal, "Cl"),
        )
    site = "[c;D3;$(c1cc2n(-[CX4])cc(-C(=O)[OH])c(=O)c2cc1):1]"
    ring = "$(N(-@[CX4])-@[CX4])"
    yield (
        _QUINOLONE,
        site + f"-[Cl:2].[NH;D2;+0;{ring}:3]>>[c:1]-[NH0:3].[ClH:2]",
        site + f"-!@[NH0;D3;+0;{ring}:3]>>[c:1]Cl.[NH:3]",
        "Excess free cyclic amine with enough base to neutralize the acid. "
        "Model C7 substitution only, then restore the free acid in workup. "
        "Compare both NH sites of substituted piperazines, other ring positions, "
        "salt formation and bis-arylation. HCl is formal.",
        ("CCn1cc(C(=O)O)c(=O)c2ccc(Cl)cc21", "C1CNCC1"),
        ("CCn1cc(C(=O)O)c(=O)c2ccc(N3CCCC3)cc21", "Cl"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "alkyl halide": "[CX4][Cl,Br,I]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]", "sulfonate": "[CX4]OS(=O)=O",
        "thiol or heterocyclic NH": "[SH,nH]", "epoxide": "[O;r3]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "activated alkene": "C=C-C=O", "isocyanate": "N=C=O",
    }
    primary = {
        **common, "free OH": "[OH]", "extra primary site": "[NH2].[NH2]",
        "other NH": "[NH;!$(N(-c)-C(=O)-c)]", "primary amine on electrophile": "cCl.[NH2]",
        "ester": "C(=O)O[#6]", "other activated nitrogen": "N-N",
    }
    return {
        _AMIDE: primary,
        _SULFONAMIDE: {**primary, "other NH": "[NH]"},
        _THIAZOLE: {**primary, "other NH": "[NH]", "another aryl halide": "cCl.c[F,Cl,Br,I]"},
        _QUINOLONE: {
            **common, "primary amine": "[NH2]", "other OH": "[OH].[OH]",
            "alcohol": "[OH]-[CX4,c]", "NH on electrophile": "[NH].cCl",
            "additional NH except piperazine":
                "[NH;!$(N1[CX4;H1,H2][CX4;H1,H2][NH][CX4;H1,H2][CX4;H1,H2]1)].[NH]",
            "third NH": "[NH].[NH].[NH]",
        },
    }
