"""Mapped isothiocyanate donors and capture by nitrogen nucleophiles."""

_CHLORIDE = "isothiocyanate formation with thiophosgene"
_DISULFIDE = "isothiocyanate formation with carbon disulfide"
_HYDRAZINE = "isothiocyanate capture by hydrazine"
_STEPS = (_CHLORIDE, _DISULFIDE, _HYDRAZINE)
_AMINE = "[NH2;D1;+0;$(N-[CX4,c]):1]"
_NCS = "[N;X2;+0;$(N-[CX4,c]):1]=[C;X2;+0:2]=[S;X1;+0:3]"


def _families():
    for name, leaving, balance, donor, products, conditions in (
        (_CHLORIDE, "(-[Cl;D1;+0:4])-[Cl;D1;+0:5]", ".[ClH:4].[ClH:5]",
         "S=C(Cl)Cl", ("Cl", "Cl"),
         "Thiophosgene and base. Amine attack and chloride loss give a thiocarbamoyl "
         "chloride; dehydrochlorination gives N=C=S. HCl counted before base capture."),
        (_DISULFIDE, "=[S;X1;+0:4]", ".[SH2:4]", "S=C=S", ("S",),
         "Carbon disulfide and base, then activate the dithiocarbamate with tosyl chloride "
         "and eliminate. CS2 alone does not establish conversion. H2S is a formal balance "
         "for sulfur and protons captured by auxiliaries, not a predicted gas product. "
         "Either sulfur can be retained."),
    ):
        reagent = "[S;X1;+0:3]=[C;+0:2]" + leaving
        yield (
            name, _AMINE + "." + reagent + ">>[NH0:1]=[C:2]=[S:3]" + balance,
            _NCS + ">>[NH2:1].[S:3]=[C:2]" + ("(Cl)Cl" if name == _CHLORIDE else "=S"),
            conditions + " Isolate before adding another amine; thiourea formation competes.",
            ("CCN", donor), ("CCN=C=S", *products),
        )
    adduct = "[NH;D2;+0;$(N-[CX4,c]):1]-[C:2](=[S:3])-[NH;D2;+0:4]-[NH2;D1;+0:5]"
    yield (
        _HYDRAZINE, _NCS + ".[NH2;D1;+0:4]-[NH2;D1;+0:5]>>" + adduct,
        adduct + ">>[NH0:1]=[C:2]=[S:3].[NH2:4]-[NH2:5]",
        "Add isolated isothiocyanate to excess hydrazine in ethanol. Nitrogen adds "
        "to the central carbon; proton transfer to the original nitrogen gives the "
        "thiosemicarbazide. Check repeated addition. No preference for labelled ends.",
        ("S=C=Nc1ccccc1", "NN"), ("NNC(=S)Nc1ccccc1",),
    )


def _restrictions():
    common = {
        "free hydroxyl or thiol": "[O,S;H1]",
        "competing electrophile": "[$([CX4][Cl,Br,I]),$([O;r3]),$(C=C-C=O),$(S(=O)(=O)[Cl,Br])]",
        "reactive carbonyl": "[CX3;H1,$(C([#6])[#6]),$(C[Cl,Br,F])]=O",
        "charged nucleophile": "[O,S,N;-]",
    }
    formation = {
        **common, "second NH": "[N,n;H1,H2].[N,n;H1,H2]",
        "existing isothiocyanate or isocyanate": "N=C=[S,O]",
    }
    return {
        _CHLORIDE: formation.copy(), _DISULFIDE: formation.copy(),
        _HYDRAZINE: {**common, "additional electrophile": "[$(C=O),$(C#N)]",
                     "second isothiocyanate": "N=C=S.N=C=S",
                     "other NH on substrate": "N=C=S.[N,n;H1,H2]"},
    }
