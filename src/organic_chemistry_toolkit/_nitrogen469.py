"""Net nitrogen transfers. Keep tautomers distinct for exact matching."""

_CYANO = "secondary amine cyanation with cyanogen bromide"
_C2 = "indole reduction at substituted C2 and unsubstituted C3"
_HYDROXY = ("cyanamide addition of hydroxylamine (imino form)",
            "cyanamide addition of hydroxylamine (hydroxyimino form)")
_INDOLINE = ("indole reduction at unsubstituted C2 and C3",
             "indole reduction at unsubstituted C2 and substituted C3")
_UREA = "secondary arylalkyl amine addition to alkyl isocyanate"
_OXAZOLINE = "oxazoline closure with 2-bromoethylamine and an acyl chloride"
_BENZYL = "benzyl bromide N-substitution on a benzene-formylated indole"
_DIAMINE = "chloroazine mono-substitution with an unprotected piperazine"
_GLYCOL = "chloroazine mono-substitution with ethylene glycol"
_STEPS = (_CYANO, *_HYDROXY, *_INDOLINE, _C2, _UREA, _OXAZOLINE, _BENZYL, _DIAMINE, _GLYCOL)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    site = _activated_ipso(*_AZINE_SITES)
    for name, atom, partner, product in (
        (_DIAMINE, "N;$(N1[CX4][CX4][NH][CX4][CX4]1)", "N1CCNCC1", "c1ccnc(N2CCNCC2)c1"),
        (_GLYCOL, "O;$(O[CH2][CH2][OH])", "OCCO", "c1ccnc(OCCO)c1"),
    ):
        symbol = atom[0]
        yield (
            name, site + f"-[Cl:2].[{atom};H1:3]>>[c:1]-[{symbol}H0:3].[ClH:2]",
            site + f"-!@[{atom};H0:3]>>[c:1]Cl.[{symbol}H:3]",
            ("Excess neutral piperazine and mild base. Compare both free N sites. "
             "Avoid strong base that could activate a secondary carboxamide spectator. "
             if name == _DIAMINE else "Excess ethylene glycol with controlled alkoxide formation. ") +
            "Limit haloazine and check bis-substitution, cyclization and other activated "
            "halides. HCl represents the acid equivalent trapped by base.",
            ("Clc1ccccn1", partner), (product, "Cl"),
        )
    dialkyl = "$(N(-[CX4])-[CX4])"
    cyano = f"[NH0;D3;+0;{dialkyl}:1]-[C;D2:2]#[NH0;D1:3]"
    yield (
        _CYANO, f"[NH;D2;+0;{dialkyl}:1].[Br:4]-[C:2]#[N:3]>>" + cyano + ".[BrH:4]",
        cyano + ">>[NH:1].Br-[C:2]#[N:3]",
        "Secondary amine attack at cyanogen carbon with base capture of formal HBr. "
        "Check competing nitrogen sites and hydrolysis.",
        ("CCNC", "BrC#N"), ("CCN(C)C#N", "Br"),
    )
    for name, end, product in zip(_HYDROXY, ("(=[NH:3])-[NH:4]", "(-[NH2:3])=[NH0:4]"),
                                  ("CCN(C)C(=N)NO", "CCN(C)C(N)=NO")):
        adduct = f"[NH0;D3;+0;{dialkyl}:1]-[C:2]" + end + "-[OH:5]"
        yield (
            name, cyano + ".[NH2;D1:4]-[OH:5]>>" + adduct,
            adduct + ">>" + cyano + ".[NH2:4]-[OH:5]",
            "Free hydroxylamine in aqueous alcohol, then neutralize. N addition and proton "
            "transfer give an N-hydroxyguanidine. The two drawings are tautomers; no "
            "tautomer or geometric preference assigned. Compare O attack and hydrolysis.",
            ("CCN(C)C#N", "NO"), (product,),
        )
    for name, before, after, side in zip(_INDOLINE, ("cH", "cH0"), ("CH2", "CH"), ("", "(C)")):
        fused = "[c;R2;$(c1ccccc1):4]:[c;R2:5]:1"
        # The fused bond remains aromatic; only the five-ring loses aromaticity.
        start = "[nH:1]1:[cH;R1:2]:[" + before + ";R1:3]:" + fused
        end = "[NH:1]1-[CH2;R1:2]-[" + after + ";R1:3]-" + fused.replace(":1", "-1")
        yield (
            name, start + ">>" + end, end + ">>" + start,
            "Acid-promoted indole protonation then iminium reduction with a compatible "
            "hydride donor and neutral workup. Check other reducible groups and acid "
            "sensitivity. No face assigned at C3.",
            ("c1ccc2[nH]cc" + side + "c2c1",), ("c1ccc2NCC" + side + "c2c1",),
        )
    start = "[nH:1]1:[cH0;R1;$(c-!@[#6]):2]:[cH;R1:3]:[c;R2;$(c1ccccc1):4]:[c;R2:5]:1"
    end = "[NH:1]1-[CH;R1;$(C-!@[#6]):2]-[CH2;R1:3]-[c;R2;$(c1ccccc1):4]:[c;R2:5]-1"
    yield (
        _C2, start + ">>" + end, end + ">>" + start,
        "Acid-promoted protonation at C3 and hydride capture at C2, then neutral "
        "workup. Allow for protonation of a pendant aniline. No face is assigned "
        "at C2; check alternate reduction sites and acid sensitivity.",
        ("Cc1cc2ccccc2[nH]1",), ("CC1Cc2ccccc2N1",),
    )
    aryl = "$(N(-[CX4])-c)"
    yield (
        _UREA, f"[NH;D2;+0;{aryl}:1].[N;X2;$(N-[CX4]):2]=[C:3]=[O:4]"
        ">>[NH0:1]-[C:3](=[O:4])-[NH:2]",
        f"[NH0;D3;+0;{aryl}:1]-!@[C:3](=[O:4])-[NH;D2;$(N-[CX4]):2]"
        ">>[NH:1].[NH0:2]=[C:3]=[O:4]",
        "Dry secondary arylalkyl amine and alkyl isocyanate, then workup. Addition and "
        "proton transfer give a urea. Check reduced amine nucleophilicity and moisture.",
        ("CNc1ccccc1", "CCN=C=O"), ("CCNC(=O)N(C)c1ccccc1",),
    )
    acyl = "[#6:1]-[C:2](=[O:3])"
    ring = "[#6:1]-[C:2]1=[NH0:4]-[CH2:5]-[CH2:6]-[O:3]-1"
    yield (
        _OXAZOLINE, acyl + "-[Cl:7].[NH2:4]-[CH2:5]-[CH2:6]-[Br:8]>>" + ring + ".[ClH:7].[BrH:8]",
        ring + ">>" + acyl + "Cl.[NH2:4]-[CH2:5]-[CH2:6]Br",
        "Acylate free 2-bromoethylamine first, then base-promoted intramolecular "
        "amide O alkylation and neutralization. Formal HCl and HBr are trapped by base. "
        "Check competing aziridine formation, hydrolysis and elimination.",
        ("CCC(=O)Cl", "NCCBr"), ("CCC1=NCCO1", "Cl", "Br"),
    )
    formyl = ".[c;$(c1ccccc1):4]-[CH:5]=[O:6])"
    site = "$(n1ccc2ccccc12)"
    benzyl = "[CH2;$(C-c1ccccc1):2]"
    yield (
        _BENZYL, f"([nH;{site}:1]" + formyl + "." + benzyl + "-[Br:3]"
        ">>([nH0:1]-[CH2:2]" + formyl + ".[BrH:3]",
        f"([nH0;{site}:1]-!@" + benzyl + formyl + ">>([nH:1]" + formyl + ".[CH2:2]Br",
        "Mild carbonate base and primary benzyl bromide in polar aprotic medium. "
        "HBr denotes the captured acid equivalent. Check C alkylation and aldehyde "
        "compatibility; no site preference inferred.",
        ("O=Cc1ccc2[nH]ccc2c1", "BrCc1ccccc1"), ("O=Cc1ccc2n(Cc3ccccc3)ccc2c1", "Br"),
    )


def _restrictions():
    common = {"charged site": "[!+0]", "epoxide": "[O;r3]", "thiol": "[SH]",
              "isotopic H": "[#1;!0*]", "sulfonyl halide": "S(=O)[F,Cl,Br,I]"}
    mild = {**common, "alkyl halide": "[CX4][Cl,Br,I]", "acyl halide": "C(=O)[Cl,Br,I]",
            "free OH": "[OH]-[#6]", "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]"}
    single = {**mild, "primary amine": "[NH2]", "additional NH": "[NH,nH].[NH,nH]"}
    return {
        _DIAMINE: {**mild, "other NH": "[NH2,nH]", "extra NH": "[NH].[NH].[NH]",
                   "NH on electrophile": "cCl.[NH;!$(N(-[CX4])-C(=O)-c)]",
                   "Michael acceptor": "C=C-C=O"},
        _GLYCOL: {**mild, "free OH": "[OH].cCl", "other NH": "[NH,NH2,nH]",
                  "ester exchange": "[#6]C(=O)O[CX4]"},
        _CYANO: {**single, "tertiary amine or sulfide": "[$([N;D3;!$(N-C=O)]),SX2]"},
        **{n: {**mild, "extra nitrile": "C#N.C#N", "ester": "[#6]C(=O)O",
               "other NH": "[NH,nH,$([NH2]-[#6])]"} for n in _HYDROXY},
        _C2: {**single, "primary amine": "[NH2;!$(N-c)]", "multiple anilines": "[NH2].[NH2]",
              "acid sensitive group": "[$(C(O)O),$(OC(C)(C)C),$(O[Si])]",
              "other reducible group": "[$(C=C),$(C=N),$(C#N),$(N=O)]"},
        **{n: {**single, "acid sensitive group": "[$(C(O)O),$(OC(C)(C)C),$(O[Si])]",
               "other reducible group": "[$(C=C),$(C=N),$(C#N),$(N=O)]"} for n in _INDOLINE},
        _UREA: {**single, "multiple isocyanates": "N=C=O.N=C=O", "amino isocyanate": "[NH].N=C=O"},
        _OXAZOLINE: {**common, "additional NH or OH": "[NH,NH2,nH,OH].C(=O)Cl",
                     "extra acyl chloride": "C(=O)Cl.C(=O)Cl",
                     "alkyl halide on acyl donor": "[CX4][Cl,Br,I].C(=O)Cl"},
        _BENZYL: {**common, "other nucleophile": "[OH,N,nH0,SH,SX2]", "additional NH": "[nH].[nH]",
                  "extra halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]", "extra carbonyl": "C=O.C=O",
                  "carbonyl on benzyl donor": "C=O.[CX4]Br"},
    }
