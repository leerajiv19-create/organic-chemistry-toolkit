"""Single net aminations of activated fluorobenzenes and chlorothiadiazoles."""

_ARYL = tuple("activated aryl fluoride substitution with a " + donor
              for donor in ("primary amine", "secondary amine", "lactam nitrogen"))
_THIA = "chloro-1,3,4-thiadiazole substitution with a cyclic secondary amine"
_EXO = "chloro-1,3,4-thiadiazole substitution with an exocyclic secondary amine"
_O_ATTACK = "activated aryl fluoride substitution at amino alcohol oxygen"
_O_TRANSFER = "O-sulfonylation of an N-aryl amino alcohol"
_N_TRANSFER = "N-sulfonylation of an N-aryl amino alcohol"
_TRANSFERS = (_O_TRANSFER, _N_TRANSFER)
_STEPS = (*_ARYL, _THIA, _EXO, _O_ATTACK, *_TRANSFERS)


def _site():
    from ._advanced_families import _activated_ipso, _ARYL_ACCEPTOR

    # Ring-N activation belongs to the separate azine families.
    sulfonamide = "S(=O)(=O)[NH0;D3;+0;$(N(-[CX4])-[CX4])]"
    return _activated_ipso(f"c1ccccc1-{_ARYL_ACCEPTOR}", f"c1ccc(-{_ARYL_ACCEPTOR})cc1",
                           f"c1ccccc1-{sulfonamide}", f"c1ccc(-{sulfonamide})cc1")


def _families():
    site = _site()
    spectator = ".[NX3;H1,H2;+0;!$(N-[!#6]);!$(N-[CX2,CX3]):4])"
    yield (
        _O_ATTACK, site + "-[F:2].([OH;$(O-[CX4;!H0]):3]" + spectator
        + ">>([c:1]-[OH0:3].[N:4]).[FH:2]",
        "(" + site + "-!@[O;D2;$(O-[CX4;!H0]):3]" + spectator
        + ">>[c:1]F.([OH:3].[N:4])",
        "Alkoxide formation before activated aryl substitution. Compare direct amine "
        "attack, competing ester aminolysis and further substitution. Formal HF before capture.",
        ("N#Cc1ccc(F)cc1", "NCCO"), ("N#Cc1ccc(OCCN)cc1", "F"),
    )
    sulfur = "[#6:1]-[S;D4;+0:2](=[O:3])(=[O:4])"
    aniline = ".[NH;D2;$(N(-c)-[CX4]):8])"
    alcohol = ".[CX4;!H0:6]-[OH:7])"
    retained = ".[C:6]-[OH:7])"
    yield (
        _N_TRANSFER, sulfur + "-[Cl:5].([NH;D2;$(N(-c)-[CX4]):8]" + alcohol
        + ">>([*:1]-[S:2](=[O:3])(=[O:4])-[NH0:8]" + retained + ".[ClH:5]",
        "(" + sulfur + "-!@[NH0;D3;$(N(-c)-[CX4]):8]" + alcohol
        + ">>[*:1]-[S:2](=[O:3])(=[O:4])Cl.([NH:8]" + retained,
        "Aniline nitrogen attacks sulfur with base capture of formal HCl. Check "
        "competing oxygen attack and multiple sulfonylations; no exclusive site assumed.",
        ("CS(=O)(=O)Cl", "OCCNc1ccccc1"), ("CS(=O)(=O)N(CCO)c1ccccc1", "Cl"),
    )
    yield (
        _O_TRANSFER, sulfur + "-[Cl:5].([CX4;!H0:6]-[OH:7]" + aniline
        + ">>([*:1]-[S:2](=[O:3])(=[O:4])-[OH0:7]-[C:6].[N:8]).[ClH:5]",
        "(" + sulfur + "-!@[O;D2:7]-[CX4;!H0:6]" + aniline
        + ">>[*:1]-[S:2](=[O:3])(=[O:4])Cl.([C:6]-[OH:7].[N:8])",
        "Conditional O transfer to a preformed alkoxide with limiting sulfonyl chloride. "
        "Compare N-sulfonylation and possible intramolecular displacement of the sulfonate. "
        "Check amine protection before relying on isolation. Formal HCl before base capture.",
        ("CS(=O)(=O)Cl", "OCCNc1ccccc1"), ("CS(=O)(=O)OCCNc1ccccc1", "Cl"),
    )
    # In both directions count only carbon substituents that remain on N.
    # Specify H counts explicitly so bracketed isotope labels also round-trip.
    primary = "$(N-[CX4,c])"
    secondary = "$(N(-[CX4,c])-[CX4,c])"
    lactam = "$(N(-@[CX4,c])-@[C](=O)-@[#6])"
    for name, h, scope, amine, product in (
        (_ARYL[0], 2, primary, "CCN", "CCNc1ccc(C#N)cc1"),
        (_ARYL[1], 1, secondary, "CNC", "CN(C)c1ccc(C#N)cc1"),
        (_ARYL[2], 1, lactam, "O=C1CCCN1", "O=C1CCCN1c1ccc(C#N)cc1"),
    ):
        # The newly attached aryl C cannot stand in for a donor substituent.
        bound = scope if scope == lactam else "!$(N-[!#6]);!$(N-[CX2,CX3])"
        yield (
            name,
            site + f"-[F;D1;+0:2].[NH{h};X3;+0;{scope}:3]>>[c:1]-[NH{h-1}:3].[FH:2]",
            site + f"-!@[NH{h-1};X3;+0;{bound}:3]>>[c:1]F.[NH{h}:3]",
            ("Preform the lactam anion with strong base; check O capture and enolization. "
             if scope == lactam else "Free amine and base, warming as needed. ") +
            "Polar aprotic solvent. Net N attack at aryl C–F ortho or para to nitro, cyano, "
            "ester, ketone, sulfone or N,N-dialkylsulfonamide; HF before base capture. Compare free and lactam N "
            "sites, alcohol O attack, further substitution and ester aminolysis. No preference assigned.",
            ("Fc1ccc(C#N)cc1", amine), (product, "F"),
        )
    thia = "[c;r5;+0;$(c1nncs1):1]"
    exo = "R0;$(N(-[CX4;R])-[CX4])"
    yield (
        _EXO,
        thia + f"-[Cl;D1;+0:2].[NH;X3;+0;{exo}:3]>>[c:1]-[NH0:3].[ClH:2]",
        thia + f"-!@[NH0;X3;+0;{exo}:3]>>[c:1]Cl.[NH:3]",
        "Neutral N-alkylcycloalkylamine with base in polar solvent. Check steric "
        "hindrance, further displacement and ring stability. Formal HCl before capture.",
        ("Cc1nnc(Cl)s1", "CNC1CCCC1"), ("Cc1nnc(N(C)C2CCCC2)s1", "Cl"),
    )
    cyclic = "$(N(-@[CX4])-@[CX4])"
    yield (
        _THIA,
        thia + f"-[Cl;D1;+0:2].[NH;X3;+0;{cyclic}:3]>>[c:1]-[NH0:3].[ClH:2]",
        thia + f"-!@[NH0;X3;+0;{cyclic}:3]>>[c:1]Cl.[NH:3]",
        "Cyclic secondary amine and base in polar solvent. Net ipso chloride displacement "
        "on electron-poor 1,3,4-thiadiazole. Formal HCl before neutralization. Check ring "
        "stability, ester aminolysis and further substitution; no site preference assigned.",
        ("Cc1nnc(Cl)s1", "O1CCNCC1"), ("Cc1nnc(N2CCOCC2)s1", "Cl"),
    )


def _restrictions():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    common = {
        "charged site other than nitro": "[$([!+0]);!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "isotopic H": "[#1;!0*]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "anhydride": "C(=O)OC(=O)",
        "epoxide": "[O;r3]",
        "aldehyde": "[CH]=O",
        "competing protic site": "[OH,SH,nH]",
        "activated azine halide": _activated_ipso(*_AZINE_ACTIVATION) + "-[F,Cl,Br,I]",
    }
    return {
        **{name: {**common, "other activated halide": _site() + "-[Cl,Br,I]",
                  "competing protic site": "[SH,nH,$([OH;!$(O-[CX4;!H0])])]" if name != _ARYL[2] else "[OH,SH,nH]",
                  "alcohol on electrophile": "[OH].cF", "multiple hydroxyls": "[OH].[OH]",
                  "alkyl sulfonate": "[CX4]OS(=O)(=O)[#6]",
                  "chlorothiadiazole": "Clc1nncs1"} for name in (*_ARYL, _O_ATTACK)},
        **{name: {**common, "competing protic site": "[SH,nH,NH2]",
                      "multiple hydroxyls": "[OH].[OH]", "multiple NH": "[NH].[NH]",
                      "additional donor": "S(=O)(=O)Cl.S(=O)(=O)Cl",
                      "acyl or sulfonyl halide": "C(=O)[F,Cl,Br,I]",
                      "protic sulfonyl donor": "S(=O)(=O)Cl.[NH,OH]"} for name in _TRANSFERS},
        **{name: {**common, "activated aryl halide": _site() + "-[F,Cl,Br,I]",
                  "additional free amine": "[NH].[NX3;H1,H2;!$(N[C,S,P]=[O,S])]"}
           for name in (_THIA, _EXO)},
    }
