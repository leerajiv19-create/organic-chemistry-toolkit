"""C2 substitution between two heteroatoms; do not apply to ordinary aryl chloride."""

_THIAZOLE = "2-chlorothiazole substitution with a secondary dialkylamine"
_BENZIMIDAZOLE = "2-chlorobenzimidazole substitution with a secondary dialkylamine"
_STEPS = (_THIAZOLE, _BENZIMIDAZOLE)


def _families():
    for name, query, ring, caution in (
        (_THIAZOLE, "c1[nH0;D2]ccs1", "c1nccs1",
         "Check ester aminolysis when an ester is present."),
        (_BENZIMIDAZOLE, "c1[nH0;D2]c2ccccc2[nH]1", "c1nc2ccccc2[nH]1",
         "Allow for benzimidazole proton transfer and competing N-arylation. "
         "Keep the supplied NH drawing; check O capture by any tertiary alcohol."),
    ):
        site = f"[c;R1;+0;$({query}):1]"
        yield (
            name, site + "-[Cl;D1:2].[NH;D2;+0;$(N(-[CX4])-[CX4]):3]"
            ">>[c:1]-[NH0:3].[ClH:2]",
            site + "-!@[NH0;D3;+0;$(N(-[CX4])-[CX4]):3]>>[c:1]Cl.[NH:3]",
            "Free secondary amine and mild base. Net displacement at C2 of the "
            "azole. HCl is formal before acid capture. " + caution,
            ("Cl" + ring, "CNC"), ("CN(C)" + ring, "Cl"),
        )


def _restrictions():
    shared = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "amine on electrophile": "cCl.[NH]", "additional amine": "[NH].[NH]",
        "primary amine": "[NH2]", "alkyl halide": "[CX4][Cl,Br,I]",
        "additional aryl halide": "cCl.c[F,Cl,Br,I]", "epoxide": "[O;r3]",
        "thiol": "[SH]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "carbonyl competitor": "[$([CH]=O),$([#6]C(=O)[#6]),$(C=CC=O)]",
        "NH heterocycle on amine": "[nH].[NH]",
    }
    return {
        _THIAZOLE: {**shared, "protic competitor": "[OH,nH]"},
        _BENZIMIDAZOLE: {**shared, "other NH heterocycle": "[nH].[nH]",
                         "other OH": "[OH;!$(O-C([#6])([#6])[#6])]",
                         "multiple alcohols": "[OH].[OH]"},
    }
