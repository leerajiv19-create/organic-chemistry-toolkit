"""Conditional partner transfers with explicit atom and coproduct accounting."""

_ALKYL = "arylacetonitrile alpha alkylation with a cyclic secondary bromide"
_HYDRATE = "selective nitrile hydration with explicit water"
_SULFONYL = "cyclic secondary amine sulfonylation alongside an aryl amine"
_ETHER = "phenolic displacement on a secondary alpha-bromo ester"
_ALKOXIDE = "primary alkoxide displacement on a secondary alpha-bromo ester"
_DEOXY = "benzylic deoxygenation of a beta-hydroxy ester"
_IONIC = "ionic deoxygenation of a diaryl or propargylic benzylic alcohol"
_BROMO = "aryl methyl ketone alpha bromination with bromine"
_ARYL = ("primary aryl amine sulfonylation alongside a cyclic secondary amine",
         "secondary aryl amine sulfonylation alongside a cyclic secondary amine")
_SITES = (_SULFONYL, *_ARYL)
_STEPS = (_ALKYL, _HYDRATE, *_SITES, _ETHER, _ALKOXIDE, _DEOXY, _BROMO, _IONIC)


def _families():
    # A secondary benzylic carbinol without a conventional beta-H.
    # The second carbon is aromatic or an internal alkyne carbon.
    other = "[$(c1ccccc1),$(C#C-[#6]):3]"
    aryl = "[c;$(c1ccccc1):1]-"
    yield (
        _IONIC,
        aryl + "[CH;R0;D3;+0:2]([OH;D1;+0:4])-" + other
        + ">>[c:1]-[CH2:2]-[*:3].[OH2:4]",
        aryl + "[CH2;R0;D2;+0:2]-" + other + ">>[c:1]-[CH:2](O)-[*:3]",
        "Acid-promoted hydrosilane reduction followed by aqueous workup. "
        "Net two H added; water is formal. Compare propargylic rearrangement "
        "to an allene, alkyne reduction and acid sensitivity. Free carboxylic "
        "acid can consume silane. No preference assigned; the reverse cut "
        "cannot identify the starting alcohol configuration.",
        ("OC(c1ccccc1)C#CC",), ("CC#CCc1ccccc1", "O"),
    )
    ester = "[C;D3;+0:2](=[O;D1:3])-[O;D2;+0:4]-[CX4:5]"
    # Preserve the order of the two retained neighbours in both directions.
    alpha = "[CH3,CH2;X4:6]-[C@H;R0;+0:1](-" + ester + ")-"
    inverted = "[C:6]-[C@@H:1](-[C:2](=[O:3])-[O:4]-[C:5])-"
    phenolic_alpha = alpha.replace("CH3,CH2;", "CH3,CH2,$([CH]1[CH2][CH2]1);")
    yield (
        _ETHER, phenolic_alpha + "[Br:7].[OH:8]-[c:9]>>" + inverted + "[OH0:8]-[c:9].[BrH:7]",
        phenolic_alpha + "[O;D2:8]-[c:9]>>" + inverted + "Br.[OH:8]-[c:9]",
        "Phenoxide substitution in polar aprotic medium. Inversion at the attacked carbon; "
        "check elimination, enolization, competing ring N alkylation and ester exchange. "
        "Avoid ionizing conditions that could rearrange a cyclopropylcarbinyl center. "
        "HBr denotes the formal acid equivalent captured by base.",
        ("CC(Br)C(=O)OC", "Oc1ccccc1"), ("COC(=O)C(C)Oc1ccccc1", "Br"),
    )
    primary = "[CH2;D2;$(C-[#6]):9]"
    yield (
        _ALKOXIDE, alpha + "[Br:7].[OH:8]-" + primary + ">>" + inverted + "[OH0:8]-[CH2:9].[BrH:7]",
        alpha + "[O;D2:8]-" + primary + ">>" + inverted + "Br.[OH:8]-[CH2:9]",
        "Preform the primary alkoxide from the alcohol. Model backside substitution "
        "at the secondary alpha carbon in a polar aprotic solvent. Compare E2, "
        "transesterification and enolization before relying on inversion. Formal "
        "HBr represents the acid equivalent captured by base.",
        ("CC(Br)C(=O)OC", "CCO"), ("CCOC(C)C(=O)OC", "Br"),
    )
    # Quaternary alpha carbon prevents ordinary dehydration to the enoate.
    center = "[C;X4;H0;+0:6](-" + ester + ")-"
    yield (
        _DEOXY, "[c:7]-[C@H;+0:1](-[OH:8])-" + center + "[#6:9]"
        ">>[c:7]-[CH2:1]-" + center + "[#6:9].[OH2:8]",
        "[c:7]-[CH2;D2;+0:1]-!@" + center + "[#6:9]"
        ">>[c:7]-[CH:1](-O)-" + center + "[#6:9]",
        "Ionic benzylic reduction with a hydrosilane and acid, then aqueous workup. "
        "Water is a net coproduct. Check rearrangement, basic heterocycles and competing "
        "benzyl or tertiary ether cleavage; retention is conditional. "
        "reverse proposal leaves the removed alcohol configuration unspecified.",
        ("COC(=O)C(C)(C)C(O)c1ccccc1",), ("COC(=O)C(C)(C)Cc1ccccc1", "O"),
    )
    aryl = "[c:1]-[C;D3:2](=[O;D1:3])-"
    yield (
        _BROMO, aryl + "[CH3:4].[Br;D1:5]-[Br;D1:6]>>" + aryl + "[CH2:4]-[Br:5].[BrH:6]",
        aryl + "[CH2:4]-[Br:5]>>" + aryl + "[CH3:4].[Br:5]Br",
        "Acidic enol bromination with limited bromine. Compare electrophilic aromatic "
        "substitution, especially on alkoxyarenes, and further alpha bromination.",
        ("CC(=O)c1ccccc1", "BrBr"), ("O=C(CBr)c1ccccc1", "Br"),
    )
    aryl = "[c:1]-[CH2;D2;+0:2]-[C:3]#[N:4]"
    # Erase local configuration at the leaving site rather than transferring
    # a retained tag by default. Neither new center is assigned in the product.
    ring = "[C@H;R1;r4,r5,r6,r7;+0;$(C(@[CH2])@[CH2]):5]"
    yield (
        _ALKYL, aryl + "." + ring + "-[Br:6]>>[c:1]-[CH:2](-[C:3]#[N:4])-[CH:5].[BrH:6]",
        "[c:1]-[C@H;D3;+0:2](-[C:3]#[N:4])-!@" + ring +
        ">>[c:1]-[CH2:2]-[C:3]#[N:4].[CH:5]-Br",
        "Preform the benzylic nitrile anion with strong base in dry THF, then add bromide. "
        "HBr is a formal equivalent trapped by base. E2 can dominate secondary substitution; "
        "check overalkylation. SN2 would invert the bromide site; this connectivity-only "
        "proposal assigns neither ring configuration nor alpha facial preference.",
        ("N#CCc1ccccc1", "BrC1CCCC1"), ("N#CC(c1ccccc1)C1CCCC1", "Br"),
    )
    # The implicit-water partial hydrolysis already covers unlabeled routes.
    yield (
        _HYDRATE,
        "[c,CX4:1]-[C;D2;+0:2]#[N;D1;+0:3].[OH2;D0;+0:4]"
        ">>[*:1]-[C:2](-[NH2:3])=[OH0:4]",
        "[c,CX4:1]-[C;D3;+0:2](-[NH2;D1;+0:3])=[O;D1;+0:4]"
        ">>[*:1]-[C:2]#[NH0:3].[OH2:4]",
        "Screen mild catalytic aqueous hydration, stopping at primary amide. Net water "
        "addition and imidic acid tautomerization retain nitrile nitrogen. Check catalyst "
        "compatibility, oxygen exchange and further hydrolysis to acid.",
        ("N#Cc1ccccc1", "O"), ("NC(=O)c1ccccc1",),
    )
    sulfonyl = "[#6:1]-[S;D4;+0:2](=[O;D1:3])(=[O;D1:4])"
    cyclic = ";R;+0;$(N(@[CX4])@[CX4]):5]"
    spectator = ".[N;H1,H2;+0;$(N-c);!$(N-[!#6]);!$(N-[CX3,CX2]):7])"
    yield (
        _SULFONYL,
        sulfonyl + "-[Cl:6].([NH;D2" + cyclic + spectator +
        ">>([*:1]-[S:2](=[O:3])(=[O:4])-[NH0:5].[N:7]).[ClH:6]",
        "(" + sulfonyl + "-!@[NH0;D3" + cyclic + spectator +
        ">>[*:1]-[S:2](=[O:3])(=[O:4])-Cl.([NH:5].[N:7])",
        "Add limiting sulfonyl chloride to the free diamine with mild base. Cyclic amine "
        "attack at sulfur displaces chloride; base captures formal HCl. The aryl amine "
        "lone pair is delocalized but competing aryl N-sulfonylation and bis-sulfonylation "
        "remain possible. Check protonation and protection needs; no exclusive site assumed.",
        ("CS(=O)(=O)Cl", "Nc1ccc(C2CCNCC2)cc1"),
        ("Nc1ccc(C2CCN(S(C)(=O)=O)CC2)cc1", "Cl"),
    )
    for name, h, prefix in zip(_ARYL, (2, 1), ("", "C")):
        aryl = f"[NH{h};+0;$(N-c);!$(N-[!#6]);!$(N-[CX3,CX2]):7]"
        bound = f"[NH{h-1};+0;$(N-c);!$(N-[CX3,CX2]):7]"
        spectator = ".[NH;D2" + cyclic + ")"
        yield (
            name, sulfonyl + "-[Cl:6].(" + aryl + spectator +
            ">>([*:1]-[S:2](=[O:3])(=[O:4])-" + bound + spectator + ".[ClH:6]",
            "(" + sulfonyl + "-!@" + bound + spectator +
            ">>[*:1]-[S:2](=[O:3])(=[O:4])-Cl.(" + aryl + spectator,
            "Competing aryl nitrogen attack on sulfonyl chloride under mild base. "
            "Formal HCl is trapped by base. Free cyclic nitrogen may react instead; "
            "check selective protection before relying on the aryl product.",
            ("CS(=O)(=O)Cl", prefix+"Nc1ccc(C2CCNCC2)cc1"),
            (prefix+"N(S(=O)(=O)C)c1ccc(C2CCNCC2)cc1", "Cl"),
        )


def _restrictions():
    common = {"charged site": "[!+0]", "epoxide": "[O;r3]", "thiol": "[SH]",
              "isotopic hydrogen": "[#1;!0*]", "acyl halide": "C(=O)[F,Cl,Br,I]"}
    nitrile = {**common, "additional nitrile": "C#N.C#N", "sulfonyl halide": "S(=O)[Cl,Br]"}
    free = "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]"
    return {
        _IONIC: {**common, "other alcohol": "[OH;!$(OC=O)].[OH;!$(OC=O)]",
                 "basic or sensitive group": "[N,n,S,Si,o,s]", "peroxide": "OO",
                 "other carbonyl": "[C;!$(C(=O)[OH])]=O", "alkene": "C=C",
                 "ether": "[#6]O[#6]", "alkyl halide": "[CX4][Cl,Br,I]",
                 "terminal alkyne": "[CH]#C", "second alkyne": "C#C.C#C"},
        _ALKOXIDE: {**common, "other nitrogen": "[N,n]", "other hydroxyl": "[OH].[OH]",
                    "alkyl halide on alcohol": "[OH].[CX4][Cl,Br,I]",
                    "other halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]", "additional carbonyl": "C=O.C=O",
                    "carbonyl on alcohol": "[OH].C=O", "sulfonate": "OS(=O)=O"},
        _ETHER: {**common, "free amine": free, "protic competitor": "[nH,$([OH]-[!c])]",
                 "multiple OH": "[OH].[OH]", "halo phenol": "c[OH].[CX4][Br,Cl,I]",
                 "other halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]", "additional carbonyl": "C=O.C=O"},
        _DEOXY: {**common, "additional OH": "[OH].[OH]", "acid labile mask": "[$(C(O)O),$(O[Si]),$(OC([CH3])([CH3])[CH3])]",
                 "free amine": free, "other carbonyl": "C=O.C=O", "other unsaturation": "[$(C=C),$(C#C),$(C=N)]",
                 "alkyl halide": "[CX4][Br,Cl,I]"},
        _BROMO: {**common, "amine": free, "competing carbonyl": "C=O.C=O",
                 "other vulnerable site": "[OH,nH,$(C=C),$(C#C),SX2]", "alkyl halide": "[CX4][Br,Cl,I]"},
        _ALKYL: {**nitrile, "protic group": "[OH,NH,NH2,nH]", "terminal alkyne": "[CH]#C",
                 "carbonyl electrophile": "[CX3;!$(C(=O)N)]=O", "additional alkyl halide":
                 "[CX4][Cl,Br,I].[CX4][Cl,Br,I]", "halo nitrile": "C#N.[CX4][Cl,Br,I]"},
        _HYDRATE: {**nitrile, "activated acyl group": "C(=O)OC=O", "imine": "C=N"},
        **{name: {**common, "additional aliphatic amine":
                    "[NX3;H1,H2;!$(N-c);!$(N[C,S,P]=[O,S])]."
                    "[NX3;H1,H2;!$(N-c);!$(N[C,S,P]=[O,S])]",
                    "multiple primary aryl amines": "[NH2]c.[NH2]c",
                    "multiple secondary aryl amines": "[NH]c.[NH]c",
                    "amino donor": free + ".S(=O)(=O)Cl", "other nucleophile": "[OH,nH]",
                    "additional donor": "S(=O)(=O)Cl.S(=O)(=O)Cl", "alkyl halide": "[CX4][Cl,Br,I]"}
           for name in _SITES},
    }
