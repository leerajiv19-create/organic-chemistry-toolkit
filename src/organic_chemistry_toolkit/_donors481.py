"""Explicit acetoacetylation, vicinal diketone bromination and azine annulation."""

_DIKETENE = "alcohol acetoacetylation with diketene"
_BROMO = "aryl vicinal diketone methyl bromination with bromine"
_ALPHA = "dialkyl ketone alpha bromination with bromine"
_ORTHO = tuple(f"hydrazinoazine annulation with triethyl ortho{x}" for x in ("formate", "acetate"))
_DIAMINE = tuple(f"N-alkyl ortho-diamine cyclization with triethyl ortho{x}" for x in ("formate", "acetate"))
_CAPTURE = "terminal acyl hydrazide addition to an isothiocyanate"
_TRIAZOLE = tuple(f"acylthiosemicarbazide cyclization to a triazole {form}" for form in ("thiol", "thione"))
_STEPS = (_DIKETENE, _BROMO, _ALPHA, *_ORTHO, *_DIAMINE, _CAPTURE, *_TRIAZOLE)


def _families():
    # Acyl-O cleavage opens the beta-lactone. Its ring O becomes the
    # ketone oxygen; tautomerization protonates the exocyclic methylene.
    alcohol = "[CX4;H1,H2,H3;!$(C(-O)-[!#6]):1]"
    yield (
        _DIKETENE,
        alcohol + "-[OH;D1;+0:2].[CH2:3]=[C:4]1[CH2:5][C:6](=[O:7])[O:8]1"
        ">>[C:1]-[OH0:2][C:6](=[O:7])[CH2:5][C:4](=[O:8])[CH3:3]",
        alcohol + "-[O;D2;+0:2]-!@[C:6](=[O:7])[CH2:5][C:4](=[O:8])[CH3:3]"
        ">>[C:1]-[OH:2].[CH2:3]=[C:4]1[CH2:5][C:6](=[O:7])[O:8]1",
        "Controlled addition of diketene to dry alcohol with tertiary amine catalysis. "
        "Acyl substitution opens the lactone; show the keto tautomer. Check polymerization, "
        "transesterification and further acetoacetylation.",
        ("CCO", "C=C1CC(=O)O1"), ("CCOC(=O)CC(C)=O",),
    )
    # Map both ends so an unsymmetrical ketone can react on either side.
    backbone = "-[C;D3;+0:2](=[O;D1:3])-[CX4;+0:4]"
    yield (
        _ALPHA,
        "[CX4;!H0;+0:1]" + backbone + ".[Br;D1:5]-[Br;D1:6]"
        ">>[C:1](-[Br:5])-[C:2](=[O:3])-[C:4].[BrH:6]",
        "[CX4;+0:1](-[Br;D1:5])" + backbone + ">>[C:1]-[C:2](=[O:3])-[C:4].[Br:5]Br",
        "Limiting molecular bromine in acetic acid without radical initiation. "
        "Compare enolization on both sides and further bromination. No site or "
        "face preference. Check epimerization at other enolizable positions.",
        ("CC(C)=O", "BrBr"), ("CC(=O)CBr", "Br"),
    )
    ketone = "[C:2](=[O:3])-[C:4](=[O:5])-[c:6]"
    yield (
        _BROMO,
        "[CH3:1]-" + ketone + ".[Br;D1:7]-[Br;D1:8]>>[CH2:1](-[Br:7])-" + ketone + ".[BrH:8]",
        "[CH2:1](-[Br:7])-" + ketone + ">>[CH3:1]-" + ketone + ".[Br:7]Br",
        "Limiting bromine in acetic acid, avoiding radical initiation. Enol bromination "
        "at the sole enolizable end. Check overbromination, arene attack and diketone hydration.",
        ("CC(=O)C(=O)c1ccccc1", "BrBr"), ("BrCC(=O)C(=O)c1ccccc1", "Br"),
    )
    for name, diamine, h, side, donor, residue in zip(
        _ORTHO, _DIAMINE, (1, 0), ("", "(-[CH3:6])"), ("CCOC(OCC)OCC", "CCOC(C)(OCC)OCC"),
        ("c1nnc2ccccn12", "Cc1nnc2ccccn12"),
    ):
        hydrazine = "[nH0;r6;D2;+0:1]:[c;r6;D3:2]-[NH;D2:3]-[NH2;D1:4]"
        arms = [f"[O:{i}][CH2:{i+1}][CH3:{i+2}]" for i in (7, 10, 13)]
        ester = f"[CH{h}:5]" + side + "".join(f"({arm})" for arm in arms)
        ring = f"[nH0;r5;D3;R2:1]1:[c;R2:2]:[n:3]:[n:4]:[cH{h}:5]:1" + side
        yield (
            name, hydrazine + "." + ester + ">>" + ring + "." +
            ".".join(a.replace("[O:", "[OH:") for a in arms),
            ring + ">>" + hydrazine + f".[CH{h}:5]" + side + "(OCC)(OCC)OCC",
            "Heat with dry orthoester and remove ethanol. Terminal N condensation and "
            "closure through an adjacent azine N give the fused triazole. Compare other "
            "ring nitrogens, hydrolysis and possible Dimroth rearrangement. No ranking.",
            ("NNc1ccccn1", donor), (residue, "CCO", "CCO", "CCO"),
        )
        amino = "[NH;D2;$(N-[CX4]):1]-[c;r6:2]:[c;r6:3]-[NH2;D1:4]"
        fused = f"[nH0;r5;D3;$(n-[CX4]):1]1:[c;R2:2]:[c;R2:3]:[n:4]:[cH{h}:5]:1" + side
        yield (
            diamine, amino + "." + ester + ">>" + fused + "." +
            ".".join(a.replace("[O:", "[OH:") for a in arms),
            fused + ">>" + amino + f".[CH{h}:5]" + side + "(OCC)(OCC)OCC",
            "Heat the adjacent primary and N-alkyl amino groups with dry orthoester. "
            "Net condensation releases three ethanols; compare incomplete condensation, "
            "hydrolysis and substitution on activated heteroarenes.",
            ("CNc1ccccc1N", donor), ("Cn1c" + ("(C)" if side else "") + "nc2ccccc21", "CCO", "CCO", "CCO"),
        )
    hydrazide = "[C;$(C-[#6]):1](=[O:2])-[NH;D2:3]-[NH2;D1:4]"
    donor = "[S;D1:6]=[C:5]=[N;D2;$(N-[CX4,c]):7]"
    adduct = "[C;$(C-[#6]):1](=[O:2])-[NH;D2:3]-[NH;D2:4]-[C:5](=[S:6])-[NH;D2;$(N-[CX4,c]):7]"
    example = "CC(=O)NNC(=S)NCC"
    yield (
        _CAPTURE, hydrazide + "." + donor + ">>" + adduct,
        adduct + ">>" + hydrazide + "." + donor,
        "Warm the hydrazide with one equivalent of isothiocyanate in dry ethanol. "
        "Terminal nitrogen adds to the central carbon; isolate the open adduct. "
        "Check addition at the acylated N and further capture.",
        ("CC(=O)NN", "CCN=C=S"), (example,),
    )
    for name, branch, target in zip(_TRIAZOLE, (":[nH0:4]:[c:5](-[SH:6])", ":[nH:4]:[c:5](=[S:6])"),
                                    ("CCn1c(C)nnc1S", "CCn1c(C)n[nH]c1=S")):
        ring = "[c;R1;$(c-!@[#6]):1]1:[n:3]" + branch + ":[nH0;D3;$(n-!@[CX4,c]):7]:1"
        yield (
            name, adduct + ">>" + ring + ".[OH2:2]", ring + ">>" + adduct.replace("[O:2]", "O"),
            "Heat the isolated acylthiosemicarbazide with aqueous base, then acidify. "
            "Net N closure and dehydration. Thiol and thione are tautomer drawings, "
            "not separate yields. Check hydrolysis; acidic cyclization can favor S closure.",
            (example,), (target, "O"),
        )


def _restrictions():
    common = {"charge": "[!+0]", "alkyl halide": "[CX4][Cl,Br,I]", "thiol": "[SH]",
              "acyl halide": "C(=O)[F,Cl,Br,I]", "epoxide": "[O;r3]", "peroxide": "OO"}
    return {
        _ALPHA: {**common, "another carbonyl": "C=O.C=O", "competing enol or alkene": "C=,#C",
                 "protic site": "[OH,NH,NH2,nH]", "other nucleophile": "[N,o,s,SX2]",
                 "acid-sensitive group": "[$(C(O)O),$(OC(C)(C)C),$(O[Si])]",
                 "activated arene": "c-O", "isotopic hydrogen": "[#1;!0*]",
                 "alpha heteroatom other than sulfone": "C(=O)[CX4][!#6;!$(S(=O)(=O)[#6])]"},
        _DIKETENE: {**common, "multiple hydroxyls": "[OH].[OH]", "other NH": "[NH,NH2,nH]",
                    "carbonyl on alcohol": "[OH].C=O", "acid": "C(=O)[OH]"},
        _BROMO: {**common, "sensitive group": "[N,n,S,s,o,OH,P]", "unsaturation": "C=,#C",
                 "activated arene": "cO", "extra carbonyl": "C=O.C=O.C=O"},
        **{name: {**common, "other NH": "[NH,NH2].[NH,NH2].[NH,NH2]", "protic": "[OH,nH]",
                  "carbonyl": "C=O", "nitrile": "C#N", "sensitive ether": "c.C(O)O"}
           for name in (*_ORTHO, *_DIAMINE)},
        **{name: {**common, "other carbonyl": "C=O.C=O", "other thiocarbonyl": "C=S.C=S",
                  "other protic site": "[OH,nH]", "other amine": "[NH,NH2;!$(NN);!$(NC=S)]",
                  "nitrile": "C#N", "amino donor": "[NH,NH2].N=C=S", "multiple hydrazines": "NN.NN"}
           for name in (_CAPTURE, *_TRIAZOLE)},
    }
