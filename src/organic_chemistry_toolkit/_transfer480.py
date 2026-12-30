"""Complete structural donors for substitution, protection and sulfonylation."""

from ._primary_transfer import _CARBON, _GROUPS

_PHENOL = tuple(f"phenol O-alkylation with primary {x}" for x in ("mesylate", "tosylate", "triflate"))
_AMINE = tuple(f"primary alkylamine monoalkylation with primary {x}" for x in ("mesylate", "tosylate"))
_SECONDARY = tuple(f"secondary alkylamine substitution with primary {x}" for x in ("mesylate", "tosylate"))
_AMMONIA = tuple(f"primary benzyl {x} substitution with ammonia" for x in ("chloride", "bromide"))
_METHYL = "O-methylation of an alcohol or phenol with dimethyl sulfate"
_PHTHALOYL = "amine protection with N-ethoxycarbonylphthalimide"
_SULFONYL = "benzene ring chlorosulfonation with chlorosulfonic acid"
_SO2CL = "[S;D4:2](=[O;D1:3])(=[O;D1:4])-[Cl:5]"
_THP = "mild THP alcohol deprotection in the presence of Boc"
_OXIME = tuple(f"ketone condensation with O-{x}hydroxylamine" for x in ("methyl", "ethyl"))
_DISPLACEMENTS = (*_PHENOL, *_AMINE, *_SECONDARY)
_STEPS = (*_DISPLACEMENTS, *_AMMONIA, _METHYL, _PHTHALOYL, _SULFONYL, _THP, *_OXIME)
_BOC = "NC(=O)OC([CH3])([CH3])[CH3]"


def _families():
    from . import _aldoxime_ethers, _thp_routes

    # A separate conditional proposal, not an exception to the aqueous
    # acid rule. Both cuts keep the complete Boc group on the substrate.
    _, forward, reverse, *_ = next(row for row in _thp_routes._families() if row[0] == _thp_routes._RELEASE)
    yield (
        _THP, forward, reverse,
        "Brief mild PPTS treatment in wet alcohol, then neutralize. Model THP hydrolysis "
        "conditional on Boc survival. Check Boc loss; longer exposure or stronger acid can "
        "remove both groups. The hydroxyaldehyde represents the open hemiacetal equilibrium.",
        ("CC(C)(C)OC(=O)NCCOC1CCCCO1",), ("CC(C)(C)OC(=O)NCCO", "O=CCCCCO"),
    )
    for name, (_, tail, arm) in zip(_OXIME, _aldoxime_ethers._ARMS):
        ketone = "[CX3;+0;$(C(-[#6])-[#6]):1]"
        yield (
            name, ketone + "=[O:4].[NH2:2]-[O:3]-" + arm +
            ">>[C:1]=[NH0:2]-[O:3]-" + arm + ".[OH2:4]",
            ketone + "=[NH0;D2:2]-[O:3]-" + arm + ">>[C:1]=O.[NH2:2]-[O:3]-" + arm,
            "Free alkoxyamine under mildly acidic conditions, then isolate the oxime ether. "
            "Condensation at nitrogen releases the ketone oxygen in water. E/Z unresolved. "
            "With an alpha halide check competing displacement before assuming isolation.",
            ("CCC(C)=O", tail + "ON"), ("CCC(C)=NO" + tail, "O"),
        )
    groups = (*_GROUPS[3:], ("triflate", "OS(=O)(=O)C(F)(F)F", "O;$(OS(=O)(=O)C(F)(F)F)"))
    for i, (_, tail, leaving) in enumerate(groups):
        donor = _CARBON + f"-[{leaving};D2;+0:2]"
        yield (
            _PHENOL[i], "[OH;D1;+0;$(O-c1ccccc1):3]." + donor + ">>[OH0:3]-[C:1].[OH:2]",
            "[O;D2;+0;$(O-c1ccccc1):3]-!@" + _CARBON + ">>[OH:3].[C:1]" + tail,
            "Generate phenoxide first, then add limiting methyl or accessible primary sulfonate. "
            "SN2 at carbon. Check elimination, C-alkylation and competing nucleophiles. "
            "The sulfonic acid denotes the protonated leaving group after workup.",
            ("Oc1ccccc1", "CC" + tail), ("CCOc1ccccc1", tail),
        )
        if i < len(_AMINE):
            yield (
                _AMINE[i], "[NH2;D1;+0;$(N-[CX4]):3]." + donor + ">>[NH:3]-[C:1].[OH:2]",
                "[NH;D2;+0;$(N([CX4])[CX4]):3]-!@" + _CARBON + ">>[NH2:3].[C:1]" + tail,
                "Excess free primary alkylamine and limiting sulfonate. Model one SN2 substitution. "
                "The secondary amine can react again; compare elimination and quaternization of "
                "other amines. Sulfonic acid represents the acid equivalent captured by base.",
                ("CCN", "CCC" + tail), ("CCNCCC", tail),
            )
            yield (
                _SECONDARY[i], "[NH;D2;+0;$(N(-[CX4])-[CX4]):3]." + donor +
                ">>[NH0:3]-[C:1].[OH:2]",
                "[NH0;D3;+0;$(N(-[CX4])(-[CX4])-[CX4]):3]-!@" + _CARBON +
                ">>[NH:3].[C:1]" + tail,
                "Use excess free dialkylamine with limiting primary sulfonate. Compare SN2 "
                "with elimination and further alkylation to a quaternary ammonium salt. "
                "Sulfonic acid denotes the formal acid equivalent before base capture. "
                "Check quaternization at the substituted nitrogen of a piperazine "
                "and possible elimination or epimerization near a lactam.",
                ("CNC", "CCC" + tail), ("CCCN(C)C", tail),
            )
    for name, x in zip(_AMMONIA, ("Cl", "Br")):
        site = "[CH2;D2;+0;$(C-c1ccccc1):1]"
        yield (
            name, site + f"-[{x}:2].[NH3;D0;+0:3]>>[CH2:1]-[NH2:3].[{x}H:2]",
            site + f"-[NH2;D1;+0:3]>>[CH2:1]{x}.[NH3:3]",
            "Use excess ammonia with limiting benzyl halide. HX represents acid trapped by "
            "ammonia. Check hydrolysis and continued alkylation of the product.",
            (x + "Cc1ccccc1", "N"), ("NCc1ccccc1", x),
        )
    yield (
        _METHYL,
        "[OH;D1;+0;$(O-c1ccccc1),$(O-[CX4;!H0;!$(C(-O)-[O,N,S])]):1]."
        "[CH3:2]-[O:3]-[S:4](=[O:5])(=[O:6])-[O:7]-[CH3:8]"
        ">>[OH0:1]-[CH3:2].[OH:3]-[S:4](=[O:5])(=[O:6])-[O:7]-[CH3:8]",
        "[O;D2;+0;$(O-c1ccccc1),$(O-[CX4;!H0;!$(C(-O)-[O,N,S])]):1]-[CH3:2]"
        ">>[OH:1].[CH3:2]OS(=O)(=O)OC",
        "Form the alkoxide or phenoxide before adding dimethyl sulfate. Model a single "
        "methyl transfer. Methyl hydrogen sulfate is formal; check hydrolysis, competing "
        "amide O-alkylation and other sites.",
        ("CCO", "COS(=O)(=O)OC"), ("CCOC", "COS(=O)(=O)O"),
    )
    imide = "1[C:2](=[O:3])[c:4]2[cH:5][cH:6][cH:7][cH:8][c:9]2[C:10]1=[O:11]"
    yield (
        _PHTHALOYL,
        "[NH2;D1;+0;$(N-[CX4]):1].[CH3:17][CH2:16][O:15][C:13](=[O:14])[N:12]" + imide +
        ">>[NH0:1]" + imide + ".[NH2:12][C:13](=[O:14])[O:15][CH2:16][CH3:17]",
        "[NH0;D3;+0;$(N-[CX4]):1]" + imide + ">>[NH2:1].CCOC(=O)N" + imide,
        "N-ethoxycarbonylphthalimide and a free primary amine under mild basic conditions. "
        "The amine nitrogen enters the imide; ethyl carbamate leaves. Check competing "
        "acylation and incomplete ring closure.",
        ("CCN", "CCOC(=O)N1C(=O)c2ccccc2C1=O"), ("CCN1C(=O)c2ccccc2C1=O", "CCOC(N)=O"),
    )
    yield (
        _SULFONYL, "[cH;R1;$(c1ccccc1):1].[OH:6]-" + _SO2CL +
        ">>[cH0:1]-[S:2](=[O:3])(=[O:4])-[Cl:5].[OH2:6]",
        "[cH0;R1;$(c1ccccc1):1]-" + _SO2CL + ">>[cH:1].O-" + _SO2CL,
        "Excess chlorosulfonic acid. Compare all free benzene positions. Substituents can "
        "alter orientation and rate; no ranking. Check further substitution and activation "
        "of any carboxylic acid. Water is a formal balance, not a workup instruction.",
        ("Cc1ccccc1", "O=S(=O)(O)Cl"), ("Cc1ccc(S(=O)(=O)Cl)cc1", "O"),
    )


def _restrictions():
    from . import _thp_routes

    mild = _thp_routes._restrictions()[_thp_routes._RELEASE].copy()
    mild["tert-alkyl ether or ester"] = "[O;!$(OC(=O)N)]-[CX4](-[#6])(-[#6])-[#6]"
    mild["multiple Boc groups"] = _BOC + "." + _BOC
    common = {"charge": "[!+0]", "epoxide": "[O;r3]", "thiol": "[SH]", "peroxide": "OO",
              "acyl halide": "C(=O)[F,Cl,Br,I]", "aldehyde": "[CH]=O"}
    transfer = {**common, "alkyl halide": "[CX4][Cl,Br,I]", "additional hydroxyl": "[OH].[OH]",
                "multiple sulfonates": "[CX4]OS(=O)=O.[CX4]OS(=O)=O",
                "hydroxy sulfonate": "[OH].[CX4]OS(=O)=O", "sulfide": "[SX2]"}
    amine = {**transfer, "other nucleophile": "[OH,NH,nH]", "extra amine": "[NH2].[NH2]",
             "amino sulfonate": "[NH2].[CX4]OS(=O)=O", "ketone": "[#6]C(=O)[#6]"}
    oxygen = {**transfer, "competing nitrogen": "[#7;!$(N#C)]", "acid": "C(=O)[OH]"}
    # Only tertiary amides lack both a free amine and an amide N-H.
    methyl = {**oxygen, "aldehyde": "[CH;!$(C-N)]=O",
              "competing nitrogen": "[#7;!$(N#C);!$([NH0;D3]-C(=O))]"}
    # A tertiary lactam is distinct from a free amine. A substituted
    # piperazine still has one NH; quaternization is a competing risk.
    lactam = "[NH0;D3]-@C(=O)-@[CX4]"
    piperazine = "[NH0;D3]1(-[CX4])CC[NH]CC1"
    return {
        _THP: mild,
        **{name: {**common, "extra carbonyl": "C=O.C=O", "enone": "C=C-C=O",
                  "other free amine": "C=O.[NH,NH2]", "other alkyl halide": "[CX4;!$(CC(=O)[#6])][Cl,Br,I]",
                  "more than one alkyl halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]"} for name in _OXIME},
        **{name: oxygen for name in _PHENOL},
        _METHYL: methyl,
        **{name: amine for name in _AMINE},
        **{name: {**transfer, "other nucleophile": f"[OH,NH2,nH,NH0;!$(N#C);!$({lactam});!$({piperazine})]",
                  "multiple NH": "[NH].[NH]", "amino sulfonate": "[NH].[CX4]OS(=O)=O",
                  "reactive carbonyl": "[C;!$(C(-@[NH0;D3])-@[CX4])]=O",
                  "sulfonyl chloride": "S(=O)(=O)Cl",
                  "isotopic H": "[#1;!0*]"} for name in _SECONDARY},
        _PHTHALOYL: {**amine, "amino ester": "[NH2].C(=O)O"},
        **{name: {**common, "additional halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
                  "other nucleophile": "[NH,NH2,nH,OH]", "ester or ketone": "C=O"} for name in _AMMONIA},
        _SULFONYL: {"charge": "[!+0]", "fused ring": "[R2,R3]",
                    "another arene": "c1ccccc1.a", "other ring": "[R;!a]", "heteroatom": "[N,n,o,s,P]",
                    "other sulfur": "c.S", "unsaturation": "C=,#C",
                    "oxygen outside acid": "c.[O;!$(O=C([OH])c);!$([OH]C(=O)c)]",
                    "tertiary alkyl": "cC([#6])([#6])[#6]", "multiple acids": "[OH].[OH]"},
    }
