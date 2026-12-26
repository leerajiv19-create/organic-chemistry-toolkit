"""Explicit partners for conjugate addition, substitution and annulation."""

_CYANOETHYL = ("cyanoethylation of a primary amine with acrylonitrile",
               "cyanoethylation of a secondary amine with acrylonitrile")
_SULFIDE = tuple(f"aryl {x} coupling with an alkanethiol" for x in ("bromide", "iodide"))
_OXIME = "ketoxime O-sulfonylation with a sulfonyl chloride"
_ACETYL = "thiophenol S-acetylation with acetic anhydride"
_BOC = "pyrrole or indole N-protection with Boc2O"
_INDOLE = "pyrrole or indole N-alkylation with a Boc aminoalkyl bromide"
_FURAN = "ortho-iodophenol or hydroxypyridine annulation with a terminal alkyne"
_ISOQUINOLINE = "Bischler-Napieralski cyclodehydration of a phenethylamide"
_IMIDE = "maleic anhydride derivative cyclization with an amino alcohol"
_MANNICH = "N-substituted pyrrole aminomethylation with an N-hydroxymethyl amine"
_AZO = "phenol coupling with an arenediazonium ion"
_SMe = ("methylthio diazine displacement with a secondary amine",
        "methylthio diazine displacement with an amino alcohol oxygen")
_ALPHA = "alpha chlorination of a methyl ketone with sulfuryl chloride"
_CYCLIC = "cyclic ketimine reduction to a secondary amine"
_CARBAMATE = "primary arylamine acylation with an alkyl chloroformate"
_CHROMENE = "aryl propargyl ether rearrangement and cyclization to a chromene"
_STEPS = (*_CYANOETHYL, *_SULFIDE, _OXIME, _ACETYL, _BOC, _INDOLE, _FURAN,
          _ISOQUINOLINE, _IMIDE, _MANNICH, _AZO, *_SMe, _ALPHA, _CYCLIC, _CARBAMATE, _CHROMENE)


def _families():
    yield (
        _CYCLIC, "[C;H0;r5,r6;$(C([#6])[#6]):1]=@[N;D2;$(N[CX4]):2]>>[CH:1]-[NH:2]",
        "[CH;r5,r6;$(C([#6])[#6]):1]-@[NH;D2;$(N[CX4]):2]>>[CH0:1]=[NH0:2]",
        "Borohydride in alcohol, then aqueous workup. Net H addition at each end of the imine. "
        "Compare both faces; no configuration assigned.",
        ("CC1=NCCCC1",), ("CC1NCCCC1",),
    )
    yield (
        _CARBAMATE, "[NH2;$(Nc):1].[Cl:2]-[C:3](=[O:4])-[O:5]-[CH2,CH3:6]"
        ">>[NH:1]-[C:3](=[O:4])-[O:5]-[C:6].[ClH:2]",
        "[NH;$(Nc):1]-!@[C:3](=[O:4])-[O:5]-[CH2,CH3:6]>>[NH2:1].Cl[C:3](=[O:4])-[O:5]-[C:6]",
        "Alkyl chloroformate and mild base. Check ring nitrogen acylation and hydrolysis. "
        "Formal HCl is trapped by base.",
        ("Nc1nccs1", "CCOC(=O)Cl"), ("CCOC(=O)Nc1nccs1", "Cl"),
    )
    ether = "[cH;$(c1ccccc1):1]:[c:2]-[O:3]-[CH2:4]-[C:5]#[CH:6]"
    chromene = "[cH0;$(c1ccccc1):1]1:[c:2]-[O:3]-[CH2:4]-[CH:5]=[CH:6]-1"
    yield (
        _CHROMENE, ether + ">>" + chromene, chromene + ">>" + ether,
        "Thermal propargyl Claisen rearrangement and cyclization via an allenyl phenol. "
        "Check both ortho positions, competing benzofuran formation and heat-sensitive groups.",
        ("C#CCOc1ccccc1",), ("C1=CCOc2ccccc21",),
    )
    for name, h, amine, goal in zip(_CYANOETHYL, (2, 1), ("CCN", "CNC"),
                                    ("CCNCCC#N", "CN(C)CCC#N")):
        free = f"[NH{h};+0;!$(N-[!#6]);!$(N-[CX2,CX3,c]):1]"
        joined = f"[NH{h-1};+0;!$(N-[!#6]);!$(N-[CX2,CX3,c]):1]"
        chain = "[CH2:2]=[CH:3]-[C:4]#[N:5]"
        yield (
            name, chain + "." + free + ">>" + joined + "-[CH2:2]-[CH2:3]-[C:4]#[N:5]",
            joined + "-!@[CH2:2]-[CH2:3]-[C:4]#[N:5]>>" + chain + "." + free,
            "Controlled aza-Michael addition to limiting acrylonitrile, then proton transfer. "
            "Compare repeated addition, polymerization and base-catalyzed side reactions.",
            ("C=CC#N", amine), (goal,),
        )
    for name, x in zip(_SULFIDE, ("Br", "I")):
        yield (
            name, f"[c:1]-[{x}:2].[SH:3]-[CX4:4]>>[c:1]-[SH0:3]-[C:4].[*H:2]",
            f"[c:1]-!@[S;D2;+0:3]-[CX4:4]>>[c:1]{x}.[SH:3]-[C:4]",
            "Ligated copper or palladium catalyst and mild base. Check disulfide formation, "
            "thiol addition to carbonyls, other halides and catalyst poisoning. Formal HX before capture.",
            (x + "c1ccccc1", "CCS"), ("CCSc1ccccc1", x),
        )
    sulfur = "[#6:1]-[S;D4:2](=[O:3])(=[O:4])"
    oxime = "[N;D2:6]=[C;$(C(-[#6])-[#6]):7]"
    yield (
        _OXIME, sulfur + "-[Cl:8].[OH:5]-" + oxime +
        ">>" + sulfur + "-[OH0:5]-" + oxime + ".[ClH:8]",
        sulfur + "-!@[O;D2:5]-" + oxime + ">>" + sulfur + "Cl.[OH:5]-" + oxime,
        "Cold sulfonyl chloride and base. Formal HCl is trapped. Check E/Z isomerization, "
        "Beckmann rearrangement and fragmentation before isolation.",
        ("CS(=O)(=O)Cl", "CC(C)=NO"), ("CC(C)=NOS(C)(=O)=O", "Cl"),
    )
    yield (
        _ACETYL, "[c:1]-[SH:2].[CH3:3]-[C:4](=[O:5])-[O:6]-[C:7](=[O:8])-[CH3:9]"
        ">>[c:1]-[SH0:2]-[C:4](=[O:5])-[CH3:3].[OH:6]-[C:7](=[O:8])-[CH3:9]",
        "[c:1]-!@[S;D2:2]-[C:4](=[O:5])-[CH3:3]>>[c:1]-[SH:2].[CH3:3]-[C:4](=[O:5])OC(C)=O",
        "Acetic anhydride, mild base and aqueous acid workup. Check mixed anhydride "
        "formation on free acids and disulfide formation. Avoid prolonged thioester hydrolysis.",
        ("Sc1ccccc1", "CC(=O)OC(C)=O"), ("CC(=O)Sc1ccccc1", "CC(=O)O"),
    )
    nh, linked = "[nH;$(n1cccc1):1]", "[nH0;D3;$(n1cccc1):1]"
    tert = "CX4;$(C([CH3])([CH3])[CH3])"
    boc = f"[C:2](=[O:3])-[O:4]-[{tert}:5]"
    yield (
        _BOC,
        nh + f".[C:2](=[O:3])(-[O:4]-[{tert}:5])-[O:6]-[C:7](=[O:8])-[O:9]-[{tert}:10]"
        ">>[nH0:1]-[C:2](=[O:3])-[O:4]-[C:5].[O:6]=[C:7]=[O:8].[OH:9]-[C:10]",
        linked + "-!@" + boc + ">>[nH:1].[C:2](=[O:3])(-[O:4]-[C:5])OC(=O)OC(C)(C)C",
        "Boc2O with catalytic DMAP and mild base, then workup. N-acylation with carbonate "
        "decomposition. Check competing C-acylation and acid sensitivity.",
        ("c1cc[nH]c1", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"),
        ("CC(C)(C)OC(=O)n1cccc1", "O=C=O", "CC(C)(C)O"),
    )
    chain = "[CH2;$(C[CH2]NC(=O)OC(C)(C)C),$(C[CH2][CH2]NC(=O)OC(C)(C)C):2]"
    yield (
        _INDOLE, nh + "." + chain + "-[Br:3]>>[nH0:1]-[CH2:2].[BrH:3]",
        linked + "-!@" + chain + ">>[nH:1].[CH2:2]Br",
        "Generate the pyrrolic anion first; add primary bromoalkyl carbamate. Check C attack, "
        "elimination and cyclization of the carbamate. Formal HBr before base capture.",
        ("c1cc[nH]c1", "CC(C)(C)OC(=O)NCCBr"), ("CC(C)(C)OC(=O)NCCn1cccc1", "Br"),
    )
    ring = "$(c1ccccc1),$(c1ccncc1),$(c1cnccc1)"
    hydroxy = f"[OH:1]-[c;R1;{ring}:2]:[c;R1:3]"
    alkyne = "[CH:4]#[C:5]-[#6:6]"
    fused = f"[o;R1:1]1:[c;R2;{ring}:2]:[c;R2:3]:[cH;R1:4]:[c;R1:5]:1-[#6:6]"
    yield (
        _FURAN, hydroxy + "-[I:7]." + alkyne + ">>" + fused + ".[IH:7]",
        fused + ">>" + hydroxy + "I." + alkyne,
        "Sonogashira coupling at iodide followed by intramolecular oxygen attack and proton "
        "transfer. Formal HI before capture. Check homocoupling, competing halides, pyridone "
        "tautomerism and arrest at the open alkyne.",
        ("Oc1ccccc1I", "C#CC"), ("Cc1cc2ccccc2o1", "I"),
    )
    start = "[cH;R1;$(c1ccccc1):1]:[c;R1:2]-[CH2:3]-[CH2:4]-[NH:5]-[C:6](-[#6:7])"
    end = "[cH0;R2;$(c1ccccc1):1]1:[c;R2:2]-[CH2:3]-[CH2:4]-[NH0:5]=[C:6]-1-[#6:7]"
    yield (
        _ISOQUINOLINE, start + "=[O:8]>>" + end + ".[OH2:8]",
        end + ">>" + start + "=O",
        "Bischler-Napieralski activation of the secondary amide with POCl3, heat, then "
        "basic workup. Net water loss; check ring activation, both ortho sites and oxidation.",
        ("CC(=O)NCCc1ccccc1",), ("CC1=NCCc2ccccc21", "O"),
    )
    maleic = "1-[C:2](=[O:3])-[C:4]=[C:5]-[C:6]-1=[O:7]"
    amino = "(-[CH2:8]-[CH2:9]-[OH:10])"
    yield (
        _IMIDE, "[O:1]" + maleic + ".[NH2:11]-[CH2:8]-[CH2:9]-[OH:10]>>[NH0:11]" + amino + maleic + ".[OH2:1]",
        "[NH0:11]" + amino + maleic + ">>O" + maleic + ".[NH2:11]-[CH2:8]-[CH2:9]-[OH:10]",
        "Ethanolamine opens the cyclic anhydride; dehydrate the amic acid and neutralize. "
        "Check esterification, conjugate addition and further reaction of the alcohol.",
        ("O=C1OC(=O)C=C1", "NCCO"), ("O=C1N(CCO)C(=O)C=C1", "O"),
    )
    donor = "[N;D3;$(N([CX4])([CX4])[CX4]):1]-[CH2:2]"
    pyrrole = "$(c1[n;D3]ccc1)"
    yield (
        _MANNICH, donor + f"-[OH:3].[cH;{pyrrole}:4]>>[N:1]-[CH2:2]-[cH0:4].[OH2:3]",
        donor + f"-!@[cH0;{pyrrole}:4]>>[N:1]-[CH2:2]O.[cH:4]",
        "Use the in situ formaldehyde/secondary amine adduct under mild acid. Iminium "
        "capture at an open pyrrole alpha site then proton loss. Check further substitution.",
        ("CN(C)CO", "Cn1cccc1"), ("Cn1cccc1CN(C)C", "O"),
    )
    directed = "$(c1c([OH])cccc1),$(c1ccc([OH])cc1)"
    yield (
        _AZO, f"[c:1]-[N+:2]#[N:3].[cH;{directed}:4]>>[c:1]-[N+0:2]=[N:3]-[cH0:4]",
        f"[c:1]-[N;D2:2]=[N;D2:3]-!@[cH0;{directed}:4]>>[c:1]-[N+:2]#[N:3].[cH:4]",
        "Cold arenediazonium solution and mildly basic phenol. Net aromatic coupling; "
        "base accepts the lost proton. Compare ortho and para sites, diazonium decomposition, "
        "azo/hydrazone tautomers and E/Z isomers. Counterion omitted.",
        ("N#[N+]c1ccccc1", "Oc1ccccc1"), ("Oc1ccc(N=Nc2ccccc2)cc1",),
    )
    site = "[c;r6;$(c1ncccn1),$(c1nccnc1),$(c1ncncc1):1]"
    for name, group, bound, product in (
        (_SMe[0], "[NH;$(N([CX4])[CX4]):4]", "[NH0;$(N([CX4])[CX4]):4]", "CN(CCO)c1ncccn1"),
        (_SMe[1], "[OH;$(OCC[NH]):4]", "[OH0;$(OCC[NH]):4]", "CNCCOc1ncccn1"),
    ):
        yield (
            name, site + "-[S:2]-[CH3:3]." + group + ">>[c:1]-" + bound + ".[SH:2]-[CH3:3]",
            site + "-!@" + bound + ">>[c:1]SC." + group,
            "Nucleophilic displacement on an electron-poor diazine. Compare amine attack "
            "with alkoxide formation and O attack. Check aldehyde condensation, competing "
            "halides and further substitution. Methanethiol represents the protonated leaving group.",
            ("CSc1ncccn1", "CNCCO"), (product, "CS"),
        )
    ketone = "[#6:1]-[C:2](=[O:3])-"
    yield (
        _ALPHA, ketone + "[CH3:4].[Cl:5]-[S:6](=[O:7])(=[O:8])-[Cl:9]>>" +
        ketone + "[CH2:4]-[Cl:5].[O:7]=[S:6]=[O:8].[ClH:9]",
        ketone + "[CH2:4]-[Cl:5]>>" + ketone + "[CH3:4].[Cl:5]S(=O)(=O)Cl",
        "Limited sulfuryl chloride under non-radical enol chlorination conditions. "
        "Check overchlorination, other enols and radical substitution. SO2 and HCl are net coproducts.",
        ("CC(=O)c1ccccc1", "O=S(=O)(Cl)Cl"), ("O=C(CCl)c1ccccc1", "O=S=O", "Cl"),
    )


def _restrictions():
    basic = {"charged site": "[!+0]", "explicit isotopic hydrogen": "[#1;!0*]",
             "epoxide": "[O;r3]", "acyl halide": "C(=O)[Cl,Br,I]"}
    common = {**basic, "alkyl leaving group": "[CX4][Cl,Br,I]", "sulfonyl halide": "S(=O)[Cl,Br,I]"}
    clean = {**common, "other proton donor": "[NH,NH2,nH,OH,SH]"}
    return {
        **{n: {**common, "competing nucleophile": "[SH,OH,nH]", "multiple amines": "[NH,NH2].[NH,NH2]",
               "carbonyl": "C=O", "additional alkene": "C=C.C=C"} for n in _CYANOETHYL},
        **{n: {**common, "multiple thiols": "[SH].[SH]", "other nucleophile": "[NH,NH2,OH,nH]",
               "thiol on halide": "c[Br,I].[SH]", "Michael acceptor": "C=C-C=O"} for n in _SULFIDE},
        _OXIME: {**basic, "other nucleophile": "[SH,NH,NH2,nH,$([OH]-[#6])]",
                 "additional oxime": "N[OH].N[OH]", "additional donor": "S(=O)Cl.S(=O)Cl"},
        _ACETYL: {**common, "additional thiol": "[SH].[SH]", "other nucleophile": "[NH,NH2,nH,$([OH]-[c,CX4])]"},
        _BOC: {**common, "multiple NH": "[nH].[nH]", "other nucleophile": "[NH,NH2,OH,SH]"},
        _INDOLE: {**basic, "multiple NH": "[nH].[nH]", "other nucleophile": "[NH2,SH,OH,$([NH;!$(NC(=O)O)])]",
                  "additional halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]", "halide on ring partner": "[nH].[CX4]Br"},
        _FURAN: {**common, "other nucleophile": "[SH,nH,NH2,$([NH;!$(NC(=O)O)])]", "multiple OH": "[OH].[OH]",
                 "additional alkyne": "C#C.C#C", "additional iodide": "cI.cI", "tethered alkyne": "cI.C#C"},
        _ISOQUINOLINE: {**common, "other donor": "[OH,SH,nH,NH2]", "extra amide": "[NH].[NH]",
                        "extra carbonyl": "C=O.C=O", "deactivated ring": "cC#N"},
        _IMIDE: {**common, "other amino group": "C=O.[NH,NH2,nH,OH,SH]", "extra carbonyl": "C=O.C=O.C=O"},
        _MANNICH: {**common, "other donor": "[SH,NH,NH2,nH,$([OH]-c)]", "extra OH": "[OH].[OH]",
                   "other carbonyl": "[$([CH]=O),$([#6]C(=O)[#6])]"},
        _AZO: {**common, "charged site": "[!+0;!$([N+]#N)]", "other nucleophile": "[NH,NH2,nH,SH]",
               "tethered phenol": "[N+]#N.c[OH]", "polyphenol": "c[OH].c[OH]"},
        _CYCLIC: {**common, "other reducible group": "[$(C=O),$(C#N),$(N-O)]", "extra imine": "C=N.C=N"},
        _CARBAMATE: {**basic, "acyl halide": "[#6]C(=O)[Cl,Br,I]", "other donor": "[NH,nH,OH,SH]",
                     "multiple amines": "[NH2].[NH2]", "multiple donors": "ClC=O.ClC=O"},
        _CHROMENE: {**common, "multiple alkynes": "C#C.C#C", "other nucleophile": "[NH2,nH,OH,SH]",
                    "labile mask": "OC([CH3])([CH3])[CH3]"},
        **{n: {**common, "other nucleophile": "[SH,NH2,nH,$([OH]-c)]", "other halide": "nc[F,Cl,Br,I]",
               "multiple aliphatic amines": "[NH;$(N(C)C)].[NH;$(N(C)C)]"} for n in _SMe},
        _ALPHA: {**clean, "sulfonyl halide": "[#6]S(=O)[Cl,Br,I]", "other enol": "[CH,CH2]C(=O)[CH3]",
                 "other unsaturation": "[$(C=C),$(C#C),SX2]", "additional ketone": "[#6]C(=O)[#6].[#6]C(=O)[#6]"},
    }
