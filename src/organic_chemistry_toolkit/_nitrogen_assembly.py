"""Explicit alkyl isocyanate capture and three-carbon enaminone annulation."""

_UREA = "aryl amine addition to alkyl isocyanate"
_SECONDARY_UREA = "secondary aliphatic amine addition to alkyl isocyanate"
_ENAMINONE = "aryl methyl ketone condensation with DMF-DMA"
_PYRIMIDINE = "enaminone cyclization with guanidine"
_STEPS = (_UREA, _ENAMINONE, _PYRIMIDINE, _SECONDARY_UREA)


def _families():
    yield (
        _UREA,
        "[NH2;D1;+0;$(N-c):1].[N;X2;+0;$(N-[CX4]):2]=[C;X2;+0:3]=[O;D1;+0:4]"
        ">>[NH:1]-[C:3](=[O:4])-[NH:2]",
        "[NH;D2;+0;$(N-c):1]-!@[C;X3;+0:3](=[O:4])-!@[NH;D2;+0;$(N-[CX4]):2]"
        ">>[NH2:1].[NH0:2]=[C:3]=[O:4]",
        "Dry primary aryl amine and alkyl isocyanate. Exocyclic nitrogen addition "
        "then proton transfer. Check ring-N competition and moisture sensitivity.",
        ("Nc1ccccc1", "CCN=C=O"), ("CCNC(=O)Nc1ccccc1",),
    )
    # Two saturated carbon neighbours exclude lactam and carbamate nitrogens.
    dialkyl = "$(N(-[CX4])-[CX4])"
    yield (
        _SECONDARY_UREA,
        f"[NH;D2;+0;{dialkyl}:1].[N;X2;+0;$(N-[CX4]):2]=[C;X2;+0:3]=[O;D1;+0:4]"
        ">>[NH0:1]-[C:3](=[O:4])-[NH:2]",
        f"[NH0;D3;+0;{dialkyl}:1]-!@[C;X3;+0:3](=[O:4])-!@[NH;D2;+0;$(N-[CX4]):2]"
        ">>[NH:1].[NH0:2]=[C:3]=[O:4]",
        "Use the neutral secondary amine and alkyl isocyanate under dry conditions. "
        "Addition at the isocyanate carbon and proton transfer give a trisubstituted urea. "
        "For a retained cyclic aryl ketone check enamine formation and conjugate addition.",
        ("CNC", "CCN=C=O"), ("CCNC(=O)N(C)C",),
    )
    ketone = "[C;X3;+0;$(C-c):1](=[O;D1;+0:4])-"
    amino = "[N;D3;+0:5](-[CH3;D1:6])-[CH3;D1:7]"
    enaminone = ketone + "[CH;D2;+0:2]=[CH;D2;+0:3]-" + amino
    yield (
        _ENAMINONE,
        ketone + "[CH3;D1:2].[CH;D3;+0:3](-[O;D2;+0:8]-[CH3:9])(-[O;D2;+0:10]-[CH3:11])-" + amino
        + ">>[C:1](=[O:4])-[CH:2]=[CH:3]-[N:5]([C:6])[C:7].[OH:8][C:9].[OH:10][C:11]",
        enaminone + ">>[C:1](=[O:4])-[CH3:2].[CH:3](OC)(OC)-[N:5]([C:6])[C:7]",
        "Warm the methyl ketone with dimethylformamide dimethyl acetal (DMF-DMA) "
        "under dry conditions. The acetal CH supplies the beta carbon; two methanols "
        "leave overall. Compare alkene geometries before cyclization. With a phenol, "
        "check O-methylation and competing ring closure.",
        ("CC(=O)c1ccccc1", "COC(OC)N(C)C"), ("CN(C)C=CC(=O)c1ccccc1", "CO", "CO"),
    )
    yield (
        _PYRIMIDINE,
        enaminone + ".[NH2;D1;+0:8]-[C;D3;+0:9](=[NH;D1;+0:10])-[NH2;D1;+0:11]"
        ">>[c:1]1:[cH:2]:[cH:3]:[n:8]:[c:9](-[NH2:11]):[n:10]:1.[OH2:4].[NH:5]([C:6])[C:7]",
        "[c;D3;$(c-c):1]1:[cH:2]:[cH:3]:[n;D2;+0:8]:[c:9](-[NH2;D1;+0:11]):[n;D2;+0:10]:1"
        ">>[C:1](=O)-[CH:2]=[CH:3]-N(C)C.[NH2:8]-[C:9](=[NH:10])-[NH2:11]",
        "Warm with free guanidine. Net cyclocondensation across the enaminone "
        "releases dimethylamine and water. Guanidine supplies both ring nitrogens, "
        "C2 and its amino group. Check competing nucleophilic displacement.",
        ("CN(C)C=CC(=O)c1ccccc1", "N=C(N)N"), ("Nc1nc(-c2ccccc2)ccn1", "CNC", "O"),
    )


def _restrictions():
    common = {
        "charged species": "[!+0]",
        "protic competitor": "[OH,SH,nH]",
        "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "acyl halide": "C(=O)[Cl,Br,I]",
    }
    return {
        _UREA: {
            **common, "multiple amino sites": "[NH2].[NH2]",
            "amino isocyanate": "[NH2].N=C=O",
            "additional NH": "[NH]", "multiple isocyanates": "N=C=O.N=C=O",
            "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        },
        _SECONDARY_UREA: {
            **common, "primary amine": "[NH2]", "multiple NH sites": "[NH].[NH]",
            "amino isocyanate": "[NH].N=C=O", "multiple isocyanates": "N=C=O.N=C=O",
            "aldehyde or ketone": "[$([CH]=O),$([#6][C;!$([C;R1](@c)@[CH2])](=O)[#6])]",
            "keto isocyanate": "[#6]C(=O)[#6].N=C=O",
            "anhydride": "C(=O)OC(=O)",
        },
        _ENAMINONE: {
            **common, "free NH": "[NH,NH2]", "additional carbonyl": "C=O.C=O",
            "protic competitor": "[SH,nH,$([OH;!$(Oc)])]", "multiple phenols": "c[OH].c[OH]",
            "activated methylene": "[CH2]C#N",
        },
        _PYRIMIDINE: {
            **common, "additional carbonyl": "C=O.C=O",
            "protic site on enaminone": "C=O.[NH,NH2]",
            "activated haloazine": "[$([n;r6]:[c;r6]-[F,Cl,Br,I]),$([n;r6]:c:c:[c;r6]-[F,Cl,Br,I])]",
        },
    }
