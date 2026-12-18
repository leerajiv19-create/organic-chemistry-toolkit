"""Additional synthesis families with small, executable connectivity examples.

An absent inverse is deliberate: for example, cleavage does not identify the
lost fragment, and a product alone cannot identify an arbitrary protecting group.
"""


def _families():
    from ._carbonyl_routes import _families as carbonyl_routes
    from ._boronate_families import _boronate_families
    from ._advanced_families import _advanced_families
    yield from _boronate_families()
    yield from _advanced_families()
    yield from carbonyl_routes()
    # Name, forward rule, inverse (when curated), scope, input(s), expected product(s).
    yield (
        "terminal alkene isomerization",
        "[CH2:1]=[CH:2]-!@[CH2:3]-[CX4:4]>>[CH3:1][CH:2]=[CH:3][C:4]",
        "[CH3:1][CH:2]=!@[CH:3][CX4:4]>>[CH2:1]=[CH:2][CH2:3][C:4]",
        "Transition-metal-catalysed double-bond migration; one position only. "
        "Further migration and E/Z mixtures are possible.",
        ("C=CCCC",), ("C/C=C/CC",),
    )
    yield (
        "double Friedel-Crafts annulation",
        "[cH:1]1:[cH:2]:[cH:3]:[cH:4]:[cH:5]:[cH:6]:1."
        "[OH][CX4;H0:7]([#6:8])([#6:9])!@[CH2:10][CH2:11]!@[CX4;H0:12]([#6:13])([#6:14])[OH]"
        ">>[c:1]12:[c:2](:[cH:3]:[cH:4]:[cH:5]:[cH:6]:1)[C:7]([#6:8])([#6:9])[CH2:10][CH2:11][C:12]2([#6:13])[#6:14]",
        "[c:1]12:[c:2](:[cH:3]:[cH:4]:[cH:5]:[cH:6]:1)[CX4:7](!@[#6:8])(!@[#6:9])[CH2:10][CH2:11][CX4:12]2(!@[#6:13])!@[#6:14]"
        ">>[cH:1]1:[cH:2]:[cH:3]:[cH:4]:[cH:5]:[cH:6]:1.O[C:7]([#6:8])([#6:9])[CH2:10][CH2:11][C:12]([#6:13])([#6:14])O",
        "Formal acid-promoted double alkylation of benzene by a ditertiary 1,4-diol; cyclization competes with elimination",
        ("c1ccccc1", "CC(C)(O)CCC(C)(C)O"), ("CC1(C)CCC(C)(C)c2ccccc21",),
    )
    # Explicit donors for replay and tracing. Do not infer a discarded acyl
    # group from the ester alone.
    yield (
        "phenol acylation with anhydride",
        "[c:1][OH:2].[#6:3][C:4](=[O:5])!@[O:6][C:7](=[O:8])[#6:9]>>"
        "[c:1][O:2][C:4](=[O:5])[#6:3].[OH:6][C:7](=[O:8])[#6:9]",
        None, "Acid-catalysed acyl transfer; mixed anhydrides may give competing esters",
        ("Oc1ccccc1", "CC(=O)OC(C)=O"), ("CC(=O)Oc1ccccc1", "CC(=O)O"),
    )
    yield (
        "phenol acylation with acid chloride",
        "[c:1][OH:2].[#6:3][C:4](=[O:5])Cl>>[c:1][O:2][C:4](=[O:5])[#6:3]",
        None, "Acyl chloride and base; check competing nucleophiles",
        ("Oc1ccccc1", "CCC(=O)Cl"), ("CCC(=O)Oc1ccccc1",),
    )
    yield (
        "aryl boronic acid preparation", "[c:1][Mg][Cl,Br,I]>>[c:1]B(O)O",
        "[c:1]B([OH])[OH]>>[c:1][Mg]Br", "Trialkyl borate then hydrolysis; aryl Grignard input",
        ("Br[Mg]c1ccccc1",), ("OB(O)c1ccccc1",),
    )
    yield (
        "aryl boronic acid oxidation", "[c:1]B([OH])[OH]>>[c:1]O",
        "[c:1][OH]>>[c:1]B(O)O", "Peroxide oxidation of an aryl boronic acid",
        ("OB(O)c1ccccc1",), ("Oc1ccccc1",),
    )
    yield (
        "phenol triflation", "[c:1][OH:2]>>[c:1][O:2]S(=O)(=O)C(F)(F)F",
        "[c:1]OS(=O)(=O)C(F)(F)F>>[c:1]O", "Triflic anhydride and base; phenolic oxygen",
        ("Oc1ccccc1",), ("O=S(=O)(Oc1ccccc1)C(F)(F)F",),
    )
    yield (
        "aryl triflate Suzuki coupling", "[c:1]OS(=O)(=O)C(F)(F)F.[c:2]B([OH])[OH]>>[c:1]-[c:2]",
        "[c:1]-!@[c:2]>>[c:1]OS(=O)(=O)C(F)(F)F.[c:2]B(O)O",
        "Pd, base; aryl triflate and aryl boronic acid",
        ("O=S(=O)(Oc1ccccc1)C(F)(F)F", "OB(O)c1ccccc1"), ("c1ccccc1-c1ccccc1",),
    )
    yield (
        "aryl iodide trifluoromethylation", "[c:1]I>>[c:1]C(F)(F)F",
        "[c:1]C(F)(F)F>>[c:1]I", "Copper-mediated CF3 transfer to an aryl iodide",
        ("Ic1ccccc1",), ("FC(F)(F)c1ccccc1",),
    )
    yield (
        "aryl halide amination", "[c:1]Br.[NH;!$(NC=O):2]([CX4:3])[CX4:4]>>[c:1][N:2]([C:3])[C:4]",
        "[c:1]!@[N;X3:2]([CX4:3])[CX4:4]>>[c:1]Br.[NH:2]([C:3])[C:4]",
        "Pd-catalysed amination; secondary dialkylamine, catalyst compatibility required",
        ("Brc1ccccc1", "CNC"), ("CN(C)c1ccccc1",),
    )
    yield (
        "aryl ether coupling", "[c:1]Br.[c:2][OH:3]>>[c:1][O:3][c:2]",
        "[c:1]!@[O:3][c:2]>>[c:1]Br.[c:2][OH:3]", "Copper-catalysed aryl bromide and phenoxide coupling",
        ("Brc1ccccc1", "Oc1ccccc1"), ("c1ccccc1Oc1ccccc1",),
    )
    # Activation must be ortho or para to the actual displacement site.
    activated = "[$(c1ccc([N+](=O)[O-])cc1),$(c1ccccc1[N+](=O)[O-]):1]"
    for name, fragment, query, reagent in (
        ("hydrolysis", "O", "[OH]", "Hydroxide, neutral workup"),
        ("methoxylation", "OC", "O[CH3]", "Methoxide"),
        ("amination", "N", "[NH2]", "Ammonia"),
        ("thiomethylation", "SC", "S[CH3]", "Methanethiolate"),
        ("dimethylamination", "N(C)C", "N([CH3])[CH3]", "Dimethylamine"),
    ):
        site = activated + "F"
        scope = "; nitro-activated aryl fluoride only"
        if name == "amination":
            # Couple activation and halogen at the same ipso atom. The inverse
            # remains the original nitroaryl fluoride disconnection.
            site = ("[$(c1(F)ccc([N+](=O)[O-])cc1),$(c1(F)ccccc1[N+](=O)[O-]),"
                    "$(c1(Cl)ccccn1),$(c1(Cl)ccncc1):1][F,Cl]")
            scope = "; ortho/para nitroaryl fluoride or 2-/4-chloropyridine"
        elif name == "methoxylation":
            site = activated.replace(":1]", ",$(c1ccccn1),$(c1ccncc1):1]") + "F"
            scope = "; ortho/para nitroaryl fluoride or 2-/4-fluoropyridine"
        yield (
            "SNAr " + name, site + ">>[c:1]" + fragment,
            activated + query + ">>[c:1]F", reagent + scope,
            ("Fc1ccc([N+](=O)[O-])cc1",), ("O=[N+]([O-])c1ccc(" + fragment + ")cc1",),
        )

    for name, group, pattern, install, remove in (
        ("TMS", "[Si](C)(C)C", "[Si]([CH3])([CH3])[CH3]", "TMSCl, base", None),
        ("TBDPS", "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
         "[Si](c1[cH][cH][cH][cH][cH]1)(c1[cH][cH][cH][cH][cH]1)C([CH3])([CH3])[CH3]",
         "TBDPSCl, base", "Fluoride then workup"),
        ("PMB", "Cc1ccc(OC)cc1", "[CH2]c1[cH][cH]c(O[CH3])[cH][cH]1",
         "PMB halide, base", "DDQ; check other oxidation-sensitive groups"),
        ("MOM", "COC", "[CH2]O[CH3]", "Methoxymethyl ether formation", "Aqueous acid"),
    ):
        forward = "[CX4:1][OH:2]>>[C:1][O:2]" + group
        inverse = "[CX4:1][O:2]" + pattern + ">>[C:1][OH:2]"
        yield name + " alcohol protection", forward, inverse, install, ("CCO",), ("CCO" + group,)
        if remove:
            yield name + " deprotection", inverse, None, remove, ("CCO" + group,), ("CCO",)

    yield (
        "aldehyde dimethyl acetal formation", "[CH:1]([#6:2])=O>>[CH:1]([#6:2])(OC)OC",
        "[CH:1]([#6:2])(O[CH3])O[CH3]>>[CH:1]([#6:2])=O",
        "Methanol and acid; equilibrium", ("CCC=O",), ("CCC(OC)OC",),
    )
    yield (
        "dimethyl acetal hydrolysis", "[CX4;!$(C(O)(O)[!#6;!#1]):1]([#6:2])(O[CH3])O[CH3]>>[C:1]([#6:2])=O",
        None, "Aqueous acid; carbonyl fragment shown", ("CCC(OC)OC",), ("CCC=O",),
    )
    yield (
        "dithiane formation", "[CX3;!$(C(=O)[!#6]):1]=O>>[C:1]1SCCCS1",
        "[CX4:1]1S[CH2][CH2][CH2]S1>>[C:1]=O",
        "1,3-Propanedithiol and acid; aldehydes or ketones", ("CC(C)=O",), ("CC1(C)SCCCS1",),
    )
    yield (
        "dithiane hydrolysis", "[CX4:1]1S[CH2][CH2][CH2]S1>>[C:1]=O", None,
        "Oxidative deprotection; carbonyl fragment shown", ("CC1SCCCS1",), ("CC=O",),
    )
    yield (
        "Mozingo reduction", "[CX4:1]1S[CH2][CH2][CH2]S1>>[C:1]", None,
        "Raney nickel desulfurization of a dithiane", ("CC1(C)SCCCS1",), ("CCC",),
    )
    yield (
        "dithiane alkylation", "[CH:1]1[S:2][CH2:3][CH2:4][CH2:5][S:6]1.[CX4;H2,H3:7]Br"
        ">>[C:1]1([C:7])[S:2][C:3][C:4][C:5][S:6]1",
        "[C:1]1(!@[CX4;H2,H3:7])[S:2][CH2:3][CH2:4][CH2:5][S:6]1"
        ">>[CH:1]1[S:2][C:3][C:4][C:5][S:6]1.[C:7]Br",
        "Dithiane anion and primary alkyl bromide; polarity reversal",
        ("CC1SCCCS1", "CCBr"), ("CC1(CC)SCCCS1",),
    )
    yield (
        "nitrile alpha alkylation", "[CX4;!H0:1][C:2]#[N:3].[CX4;H2,H3:4]Br>>[C:1]([C:4])[C:2]#[N:3]",
        "[CX4:1](!@[CX4;H2,H3:4])[C:2]#[N:3]>>[C:1][C:2]#[N:3].[C:4]Br",
        "Strong base then methyl or primary bromide; competing acidic sites possible",
        ("CC#N", "CCBr"), ("CCCC#N",),
    )
    yield (
        "azide alkyne cycloaddition", "[#6:1][N:2]=[N+:3]=[N-:4].[CH;D1:5]#[C:6][#6:7]"
        ">>[#6:1][n:2]1[n+0:3][n+0:4][c:6]([#6:7])[cH:5]1",
        "[#6:1][n:2]1[n:3][n:4][c:6]([#6:7])[cH:5]1>>[#6:1][N:2]=[N+:3]=[N-:4].[CH:5]#[C:6][#6:7]",
        "Cu(I)-catalysed 1,4-triazole model", ("CCN=[N+]=[N-]", "CC#C"), ("CCn1nnc(C)c1",),
    )
    yield (
        "terminal alkyne oxidative coupling", "[#6:1][C:2]#[CH;D1:3].[CH;D1:4]#[C:5][#6:6]"
        ">>[#6:1][C:2]#[C:3][C:4]#[C:5][#6:6]",
        "[#6:1][C:2]#[C:3]!@[C:4]#[C:5][#6:6]>>[#6:1][C:2]#[CH:3].[CH:4]#[C:5][#6:6]",
        "Glaser coupling; different alkynes may give mixtures", ("CC#C", "CC#C"), ("CC#CC#CC",),
    )
    yield (
        "alkyne dibromination", "[#6:1][C:2]#[C:3][#6:4]>>[#6:1]/[C:2](Br)=[C:3](Br)/[#6:4]",
        "[#6:1]/[C:2](Br)=[C:3](Br)/[#6:4]>>[#6:1][C:2]#[C:3][#6:4]",
        "One equivalent bromine; anti addition branch", ("CC#CC",), ("C/C(Br)=C(Br)/C",),
    )
    yield (
        "alkyne tetrabromination", "[C:1]#[C:2]>>[C:1](Br)(Br)[C:2](Br)Br",
        "[C:1](Br)(Br)[C:2](Br)Br>>[C:1]#[C:2]", "Excess bromine; full addition",
        ("CC#C",), ("CC(Br)(Br)C(Br)Br",),
    )
    yield (
        "terminal alkyne double HBr addition", "[CH;D1:1]#[C:2][#6:3]>>[CH3:1][C:2](Br)(Br)[#6:3]",
        "[CH3:1][C:2](Br)(Br)[#6:3]>>[CH:1]#[C:2][#6:3]",
        "Excess HBr; polar Markovnikov pathway", ("CCC#C",), ("CCC(Br)(Br)C",),
    )
    yield (
        "vinyl bromide Suzuki coupling", "[C:1]=[C:2]Br.[c:3]B([OH])[OH]>>[C:1]=[C:2][c:3]",
        "[C:1]=[C:2]!@[c:3]>>[C:1]=[C:2]Br.[c:3]B(O)O",
        "Pd and base; connectivity model, check alkene geometry",
        ("C=CBr", "OB(O)c1ccccc1"), ("C=Cc1ccccc1",),
    )
    yield (
        "terminal alkene metathesis", "[#6:1][CH:2]=[CH2:3].[CH2:4]=[CH:5][#6:6]"
        ">>[#6:1][CH:2]=[CH:5][#6:6].[CH2:3]=[CH2:4]",
        None, "Ru catalyst; self and cross products can compete, E/Z unresolved",
        ("CCC=C", "CCC=C"), ("CCC=CCC", "C=C"),
    )
    yield (
        "five-membered ring metathesis", "[CH2:1]=[CH:2][CX4:3][CX4:4][CX4:5][CH:6]=[CH2:7]"
        ">>[CH:2]1=[CH:6][C:5][C:4][C:3]1.[CH2:1]=[CH2:7]",
        "[CH:2]1=[CH:6][CX4:5][CX4:4][CX4:3]1>>C=[CH:2][C:3][C:4][C:5][CH:6]=C",
        "Ru catalyst; terminal diene closure, competing metathesis possible",
        ("C=CCCCC=C",), ("C1=CCCC1", "C=C"),
    )
    yield (
        "six-membered ring metathesis", "[CH2:1]=[CH:2][CX4:3][CX4:4][CX4:5][CX4:6][CH:7]=[CH2:8]"
        ">>[CH:2]1=[CH:7][C:6][C:5][C:4][C:3]1.[CH2:1]=[CH2:8]",
        "[CH:2]1=[CH:7][CX4:6][CX4:5][CX4:4][CX4:3]1>>C=[CH:2][C:3][C:4][C:5][C:6][CH:7]=C",
        "Ru catalyst; terminal diene closure, competing metathesis possible",
        ("C=CCCCCC=C",), ("C1=CCCCC1", "C=C"),
    )
    yield (
        "haloform cleavage", "[#6:1][C:2](=[O:3])[CH3:4]>>[#6:1][C:2](=[O:3])O.[CH:4](I)(I)I",
        None, "Iodine, base then acid workup; methyl ketone only",
        ("CCC(C)=O",), ("CCC(=O)O", "IC(I)I"),
    )
    for name, atom, reagent in (
        ("furan", "o", "Acid-catalysed cyclodehydration"),
        ("pyrrole", "[nH]", "Ammonia and cyclodehydration"),
        ("thiophene", "s", "Thionation and cyclization"),
    ):
        yield (
            "Paal-Knorr " + name, "[#6:1][C:2](=O)[CH2:3][CH2:4][C:5](=O)[#6:6]"
            ">>[#6:1][c:2]1[cH:3][cH:4][c:5]([#6:6])" + atom + "1",
            "[#6:1][c:2]1[cH:3][cH:4][c:5]([#6:6])" + atom +
            "1>>[#6:1][C:2](=O)[CH2:3][CH2:4][C:5](=O)[#6:6]",
            reagent + "; 1,4-diketone model", ("CC(=O)CCC(C)=O",), ("Cc1ccc(C)" + atom + "1",),
        )
    yield (
        "Paal-Knorr N-substituted pyrrole",
        "[#6:1][C:2](=O)[CH2:3][CH2:4][C:5](=O)[#6:6].[NH2:7][#6:8]"
        ">>[#6:1][c:2]1[cH:3][cH:4][c:5]([#6:6])[n:7]1-[#6:8]",
        "[#6:1][c:2]1[cH:3][cH:4][c:5]([#6:6])[n:7]1-!@[#6:8]"
        ">>[#6:1][C:2](=O)[CH2:3][CH2:4][C:5](=O)[#6:6].[NH2:7][#6:8]",
        "Primary amine and 1,4-diketone; cyclodehydration",
        ("CC(=O)CCC(C)=O", "CN"), ("Cc1ccc(C)n1C",),
    )
    yield (
        "primary amine epoxide opening", "[O:1]1[CH2:2][CX4:3]1.[NH2:4][CX4:5]"
        ">>[OH:1][C:3][CH2:2][NH:4][C:5]",
        "[OH:1][CX4:3][CH2:2]!@[NH:4][CX4:5]>>[O:1]1[CH2:2][C:3]1.[NH2:4][C:5]",
        "Terminal attack or secondary sites of an internal epoxide; further alkylation possible",
        ("CC1CO1", "CN"), ("CC(O)CNC",),
    )
    yield (
        "azide epoxide opening", "[O:1]1[CH2:2][CX4:3]1>>[OH:1][C:3][CH2:2]N=[N+]=[N-]",
        "[OH:1][CX4:3][CH2:2]N=[N+]=[N-]>>[O:1]1[CH2:2][C:3]1",
        "Azide attack at terminal or internal secondary carbon, then protonation", ("CC1CO1",), ("CC(O)CN=[N+]=[N-]",),
    )
    yield (
        "terminal epoxide cyanation", "[O:1]1[CH2:2][CX4:3]1>>[OH:1][C:3][CH2:2]C#N",
        "[OH:1][CX4:3][CH2:2]C#N>>[O:1]1[CH2:2][C:3]1",
        "Cyanide attack at the terminal carbon, protonation", ("CC1CO1",), ("CC(O)CC#N",),
    )
    yield (
        "secondary amine reductive amination",
        "[CX3;!$(C(=O)[!#6]):1]=O.[NH:2]([CX4:3])[CX4:4]>>[C:1][N:2]([C:3])[C:4]",
        "[CX4;H1,H2:1]!@[NX3;H0;+0:2]([CX4:3])[CX4:4]>>[C:1]=O.[NH:2]([C:3])[C:4]",
        "Iminium formation and selective reduction", ("CC=O", "CNC"), ("CCN(C)C",),
    )
    yield (
        "Eschweiler-Clarke methylation", "[NH;!$(NC=O):1]([CX4:2])[CX4:3]>>[N:1](C)([C:2])[C:3]",
        "[N;X3;+0:1]([CH3])([CX4:2])[CX4:3]>>[NH:1]([C:2])[C:3]",
        "Formaldehyde and formic acid; secondary amine model", ("CCNCC",), ("CCN(C)CC",),
    )
    yield (
        "Weinreb organolithium addition", "[#6:1][C:2](=[O:3])N([CH3])O[CH3].[#6:4][Li]"
        ">>[#6:1][C:2](=[O:3])[#6:4]",
        "[#6:1][C:2](=[O:3])!@[#6:4]>>[#6:1][C:2](=[O:3])N(C)OC.[#6:4][Li]",
        "Organolithium addition then hydrolysis of chelated intermediate",
        ("CC(=O)N(C)OC", "CC[Li]"), ("CCC(C)=O",),
    )
    yield (
        "sulfonamide formation", "[#6:1][S:2](=[O:3])(=[O:4])Cl.[NH2:5][#6:6]"
        ">>[#6:1][S:2](=[O:3])(=[O:4])[NH:5][#6:6]",
        "[#6:1][S:2](=[O:3])(=[O:4])!@[NH:5][#6:6]>>[#6:1][S:2](=[O:3])(=[O:4])Cl.[NH2:5][#6:6]",
        "Sulfonyl chloride, primary amine and base", ("CS(=O)(=O)Cl", "CCN"), ("CCNS(C)(=O)=O",),
    )
    yield (
        "primary amine sulfonyl deprotection", "[#6:1][NH:2]S(=O)(=O)c1ccc([CH3])cc1>>[#6:1][NH2:2]",
        None, "Reductive detosylation; amine fragment shown", ("CCNS(=O)(=O)c1ccc(C)cc1",), ("CCN",),
    )
