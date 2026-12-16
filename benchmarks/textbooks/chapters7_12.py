"""Selected manual checks. Inputs are transcribed or simplified as documented."""


def cases(check):
    def guided(ref, start, goal, *steps):
        check(ref, "guided", (start, [(x, None) if isinstance(x, str) else x for x in steps]), goal)

    def grignard(ref, carbonyl, donor, goal):
        check(ref, "candidate", (carbonyl, "Grignard", donor), goal)

    for s, n in [("CC(C)=CC(C)(C)C(=O)C=C(C)C", 4), ("CN1C=C(C(=O)OCC)CCC1", 6),
                 ("CN1CC(C(=O)OCC)=CCC1", 5), ("CN1CC(C(=O)OCC)C=CC1", 3)]:
        check("7.1", "conjugated spans", s, [n])
    for s, n in [("c1cc2cccn2cc1", 9), ("O=c1cccco1", 7)]:
        check("7.2", "conjugated spans", s, [n])
    check("7.3", "resonance count", "NC(=[NH2+])N", 3)
    check("7.3", "conjugated spans", "c1ccc2ccccc2c1", [10])
    check("7.4", "resonance count", "[O-][N+]#N", 2)
    for s in ["c1cc2cccn2cc1", "O=c1cccco1"]:
        check("7.5", "aromaticity", s, "aromatic")
    for s in ["c1ccc2[nH]ccc2c1", "c1ccc2cccc-2cc1", "Nc1ncnc2[nH]cnc12"]:
        check("7.6", "aromaticity", s, "aromatic")
    check("7.7", "aromaticity", "C1=CC=CC=CC=C1", "nonaromatic")
    check("7.7", "aromaticity", "[CH-]1C=CC=C[CH-]C=C1", "aromatic")
    check("7.8", "connectivity", ("c1ccc2c(c1)CC=C2", "Br2", None), "c1ccc2c(c1)CC(Br)C2Br")
    check("7.9", "groups", "CC(O)O", ["Geminal diol"])
    check("7.9", "conjugated spans", "CN(C)C=O", [3])

    check("8.2", "dominant", ("O=C(O)c1ccccc1", 7), "O=C([O-])c1ccccc1")
    for ph, goal in [(7, "Oc1ccc(C(=O)[O-])cc1"), (12, "[O-]c1ccc(C(=O)[O-])cc1")]:
        check("8.3", "dominant", ("Oc1ccc(C(=O)O)cc1", ph), goal)
    check("8.4", "base sites", "N1CCCCC1", [0])
    check("8.4", "base sites", "C#CC(O)N1C=NCCC1", [6])
    check("8.5", "acid order", ["CC(=O)O", "Oc1ccccc1"], True)
    check("8.6", "tautomer inclusion", "O=c1cccc[nH]1", "Oc1ccccn1")
    check("8.7", "carbon signals", "[NH2+]=C1Nc2ccccc2N1", 4)
    check("8.7", "carbon signals", "O=C1C=C([O-])CC(C)(C)C1", 5)
    check("8.8", "acid order", ["Oc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]",
                                "Oc1ccc([N+](=O)[O-])cc1", "Oc1cccc(Cl)c1",
                                "Oc1ccccc1", "Oc1c(C)cc(C)c(C)c1"], True)
    for ph, goal in [(1, "[NH3+]C(CS)C(=O)O"), (7, "[NH3+]C(CS)C(=O)[O-]"),
                     (14, "NC(C[S-])C(=O)[O-]")]:
        check("8.9", "dominant", ("NC(CS)C(=O)O", ph, {0: 10.8, 3: 8.3, 6: 1.8}), goal)
    check("8.10", "blocked", ("O=CCCCO", "Grignard", "C[Mg]Br"), True)
    check("8.10", "blocked", ("OCCCBr", "Mg/ether", None), True)
    check("8.11", "acid order", ["CC(C)C(=O)O", "CCCCO", "C#Cc1ccccc1", "CC(C)NC(C)C"], True)

    grignard("9.2", "O=C1CCC1", "C=C[Mg]Br", "C=CC1(O)CCC1")
    grignard("9.2", "O=C(c1ccccc1)c1ccccc1", "Br[Mg]C#Cc1ccccc1",
             "OC(C#Cc1ccccc1)(c1ccccc1)c1ccccc1")
    grignard("9.3", "O=C(c1cncnc1)c1ccccc1Cl", "Br[Mg]c1ccc(Cl)cc1",
             "OC(c1cncnc1)(c1ccccc1Cl)c1ccc(Cl)cc1")
    for s, partner in [("CCCCCC=O", "C[Mg]Br"), ("CC=O", "CCCCC[Mg]Br")]:
        guided("9.4", s, "CCCCCC(C)=O", ("Grignard addition", partner), "Jones secondary alcohol oxidation")
    grignard("9.5", "O=C(CCN1CCCC1)c1ccccc1", "Br[Mg]C1CCCCC1",
             "OC(CCN1CCCC1)(C1CCCCC1)c1ccccc1")
    check("9.6", "blocked", ("C#CCC(=O)CCC", "Grignard", "C[Mg]Br"), True)
    grignard("9.6", "C#CCC(=O)CCC", "C[Mg]Br", "C#CCC(O)(C)CCC")
    for s, states in [("C=C(Br)c1ccccc1", ["SP2", "SP2", "SP3"] + ["SP2"]*6),
                      ("CCC(C)(Br)CC", ["SP3"]*7)]:
        check("9.7", "hybridization", s, states)
    guided("9.8", "BrC1CCCC1", "O=C(O)C1CCCC1", "Grignard formation", "Grignard carboxylation")
    guided("9.8", "O=Cc1ccccc1", "CCC(=O)c1ccccc1", ("Grignard addition", "CC[Mg]I"),
           "Jones secondary alcohol oxidation")

    check("10.2", "dominant", ("CC(=O)O", 10), "CC(=O)[O-]")
    guided("10.3", "CC(=O)Oc1ccccc1", "CCCOC(C)=O", ("transesterification", "CCCO"))
    guided("10.3", "CCCOC(C)=O", "CC(=O)NC1CCCCC1", ("ester aminolysis", "NC1CCCCC1"))
    check("10.4", "groups", "CC(C)C1COC(=O)N1", ["Carbamate"])
    check("10.5", "dominant", ("CC(N)C(=O)OCC", 1), "CC([NH3+])C(=O)OCC")
    guided("10.6", "COC(=O)CCC(=O)O", "COC(=O)CCC(=O)OC", ("esterification", "CO"))
    guided("10.7", "CN1CCCC1=O", "CNCCCC(=O)O", "lactam hydrolysis")
    grignard("10.8", "O=C1OCCCC1", "C[Mg]I", "OCCCCC(C)(C)O")
    check("10.9", "dominant", ("CC(=O)Nc1ccccc1O", 12), "CC(=O)Nc1ccccc1[O-]")
    check("10.9", "dominant", ("CC(=O)Oc1ccccc1N", 1), "CC(=O)Oc1ccccc1[NH3+]")
    guided("10.10", "O=C(O)c1ccc([N+](=O)[O-])cc1", "Cc1cccc(C)c1NC(=O)c1ccc([N+](=O)[O-])cc1",
           "acid chloride formation", ("acid chloride aminolysis", "Cc1cccc(C)c1N"))
    check("10.11", "balanced", (["CCCC(=O)C(Br)(Br)Br", "[OH-]"], ["CCCC(=O)[O-]", "BrC(Br)Br"]), True)
    for s, mass in [("OCC1(CO)CC1", 134), ("OCC1(COC(=O)c2ccccc2)CC1", 206)]:
        check("10.12", "nominal mass", s, mass)

    guided("11.2", "COC1(OC)CCCCC1", "O=C1CCCCC1", "dimethyl acetal hydrolysis")
    check("11.3", "electrophile", "C=[N+]1CCCC1", [0])
    guided("11.4", "COC(OC)CC1(CCC2OCCO2)SCCCS1",
           "O=CCC1(CCC2OCCO2)SCCCS1", "dimethyl acetal hydrolysis")
    check("11.5", "blocked", ("CC(=O)CCCBr", "Mg/ether", None), True)
    check("11.6", "groups", "C=NCC#N", ["Imine", "Nitrile"])
    guided("11.7", "CCC=O", "CCC1SCCCS1", "dithiane formation")
    check("11.8", "groups", "Nc1ccc(S(=O)(=O)c2ccc(N)cc2)cc1", ["Amine", "Sulfone"])
    check("11.9", "balanced", (["O=Cc1ccccc1", "N"], ["O", "N=Cc1ccccc1"]), True)
    for s, group in [("CC(C)N", "Amine"), ("CC(C)N=Cc1ccccc1", "Imine"),
                     ("CC(C)NC(=O)c1ccccc1", "Amide"), ("CC(C)N(Cc1ccccc1)C=Cc1ccccc1", "Enamine")]:
        check("11.10", "groups", s, [group])
    check("11.11", "groups", "CNC1CCC2(CC1)OCC(C)(C)CO2", ["Acetal", "Amine"])

    for s, n in [("CC(=[OH+])OC", 2), ("CC(=O)[OH+]C", 1)]:
        check("12.1", "resonance count", s, n)
    check("12.2", "balanced", (["O=C(C#Cc1ccccc1)c1ccccc1", "O"], ["O=C(O)c1ccccc1", "C#Cc1ccccc1"]), True)
    guided("12.3", "O=C1CCCC1", "N#CC1(O)CCCC1", "cyanohydrin formation")
    check("12.3", "arrows", ("O=C1CCCC1.[C-]#N", "carbonyl addition"), [(6, 1, 2), ((1, 0), 0, 2)])
    check("12.4", "nucleophile", "P(c1ccccc1)(c1ccccc1)c1ccccc1", [0])
    guided("12.5", "OCC(C)(C)CC(=O)O", "O=C1OCC(C)(C)C1", "gamma lactonization")
