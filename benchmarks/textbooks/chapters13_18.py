"""Selected Clayden checks. Spectral structures and stereochemical drawings are supplied."""


def cases(check):
    def step(ref, start, operation, product):
        check(ref, "guided", (start, [(operation, None)]), product)

    check("13.2", "carbon signals", "CC(=O)CCC(C)=O", 3)
    check("13.3", "nonexchangeable integrals", "COc1cc(OC)cc(C(=O)O)c1", [1, 2, 6])
    check("13.4", "integrals", "CC1=CC(C)(C)OC(=O)C1", [1, 2, 3, 6])
    nitro = "CCCC[N+](=O)[O-]"
    check("13.5", "H range", (nitro, 3, 4.40), True)
    check("13.5", "equal J", (nitro, 1), "sext")
    check("13.5", "equal J", (nitro, 2), "quint")
    check("13.5", "splitting", ("CC(C)N1CCC(=O)CC1", 1), "sept")
    check("13.5", "equal J", ("CCCC(=O)c1ccccc1", 1), "sext")
    check("13.6", "aromatic H", "O=C1Nc2ccccc2CCCC1(C)C", 4)
    check("13.7", "equal J", ("C#CCCCC(=O)CCC=C", 3), "quint")
    check("13.8", "formula", "CCCNc1ccc([N+](=O)[O-])cn1", "C8H11N3O2")
    indole = "CCOC(=O)c1c(C)[nH]c2ccc(O)cc12"
    check("13.9", "splitting", (indole, 1), "q")
    check("13.9", "H range", (indole, 1, 4.3), True)
    check("13.10", "carbon signals", "COc1ccc(C(C)C)cc1", 7)
    check("13.10", "splitting", ("COc1ccc(C(C)C)cc1", 6), "sept")

    check("14.1", "isomer count", "CC(O)(CC(=O)O)CC(=O)O", 1)
    check("14.2", "rotation", [12, -348, 372], [6, -174, 186])
    check("14.2", "distinct readings", ([12, -348, 372], 0.5), 2)
    check("14.2", "distinct readings", ([12, -348, 372], 0.25), 3)
    # 14.3 is conceptual: a macroscopic shape supplies no molecular structure.
    for s, n, pairs in [("C1CCC2=C(C1)COC2", 1, 0), ("C1CC=C2C(C1)COC2", 2, 1),
                        ("C1=CCC2C(C1)COC2", 3, 1), ("C1C=CC2C(C1)COC2", 4, 2)]:
        check("14.4", "isomer count", s, n)
        check("14.4", "enantiomer pairs", s, pairs)
    check("14.5", "isomer count", "O=C1CC(CO)CO1", 2)
    check("14.6", "isomer count", "O=C1OCCC1CCO", 2)
    check("14.7", "CIP", "N[C@@H](CS)C(=O)O", [(1, "R")])
    check("14.8", "isomer count", "OC1C(O)C(O)C(O)C(O)C1O", 9)
    check("14.8", "enantiomer pairs", "OC1C(O)C(O)C(O)C(O)C1O", 1)

    step("15.1", "COS(=O)(=O)c1ccc(Br)cc1", "sulfonate to phenyl sulfide", "CSc1ccccc1")
    check("15.2", "blocked", ("CC(C)(C)CBr", "NaN3", None), True)
    check("15.2", "candidate", ("CC(=O)CBr", "NaN3", None), "CC(=O)CN=[N+]=[N-]")
    check("15.3", "candidate", ("ClC1OCCCC1Cl", "MeOH", None), "COC1OCCCC1Cl")
    check("15.4", "candidate", ("CC(C)(C)O", "HBr", None), "CC(C)(C)Br")
    check("15.5", "balanced", (["BrCCC(=O)Cl", "N[C@H](C(=O)OCC)c1ccccc1"],
                              ["O=C1CCN1[C@H](C(=O)OCC)c1ccccc1", "Br", "Cl"]), True)
    check("15.6", "nucleophile", "CN(C)C(C)(C)C", [1])
    check("15.7", "meso", "C[C@H]1CC(C)(C)C[C@@H](C)S1", True)
    step("15.8", "ClCCCCCOC(C)=O", "halide to acetate", "CC(=O)OCCCCCOC(C)=O")
    check("15.9", "meso", "S1[C@H]2CCCCC[C@@H]12", True)
    check("15.10", "candidate", ("CC1(Br)CCOC1=O", "NaN3", None), "CC1(N=[N+]=[N-])CCOC1=O")
    step("15.11", "CCOc1ccccc1O[C@@H](c1ccccc1)[C@H](O)CO", "alcohol mesylation",
         "CCOc1ccccc1O[C@@H](c1ccccc1)[C@H](O)COS(C)(=O)=O")

    a, e = "axial", "equatorial"
    check("16.1", "chair", "C[C@H]1C[C@@H](C)C[C@@H](C)C1", [e, e, e])
    check("16.2", "chair", "BrC1CCCCC1", [e])
    check("16.2", "chair", "C[C@H]1CCCC[C@@H]1O", [e, e])
    check("16.3", "chair", "C[C@H]1CCCC[C@@H]1N", [e, e])
    for s, anti in [("C[C@]12CCCC[C@@H]1C[C@@H](Br)[C@H](O)C2", True),
                    ("C[C@]12CCCC[C@@H]1C[C@H](Br)[C@@H](O)C2", False)]:
        check("16.4", "anti", (s, "BrCCO"), anti)
    for ring in ("C[C@H](C)C[C@H](C)C", "C[C@H](C)C[C@@H](C)C"):
        step("16.5", f"O=C1{ring}1", "cyclic ketal protection", f"C1COC2(O1){ring}2")
    check("16.6", "connectivity", ("BrC12C3CCCC1CCCC2CCC3", "H2O", None), "OC12C3CCCC1CCCC2CCC3")
    check("16.7", "chair", "OC[C@H]1[C@H](O)CCC[C@H]1O", [e, e, a])
    check("16.8", "chair", "O[C@]1(c2cccc(OC)c2)CCCC[C@@H]1CN(C)C", [a, e, e])

    step("17.1", "Cc1ccc(S(=O)(=O)OCCc2ccccc2)cc1", "sulfonate elimination", "C=Cc1ccccc1")
    step("17.2", "CCC(c1ccccc1)C(O)(c1ccccc1)c1ccc(OCCN(C)C)cc1", "alcohol dehydration",
         "CCC(c1ccccc1)=C(c1ccccc1)c1ccc(OCCN(C)C)cc1")
    for p in ("CC=C(C)C", "C=CC(C)C"):
        step("17.3", "CC(O)C(C)C", "alcohol dehydration", p)
    step("17.4", "C[C@]12CCC(=O)C[C@@]1(O)CCCC2=O", "alcohol dehydration", "C[C@]12CCC(=O)C=C1CCCC2=O")
    step("17.5", "CO/C=C\\C#CC(O)c1ccccc1", "Lindlar reduction", "CO/C=C\\C=C/C(O)c1ccccc1")
    check("17.6", "aromaticity", "O=c1cc(-c2ccccc2)oc2ccccc12", "aromatic")
    step("17.7", "CN(C)CC1CCCCC1=O", "dimethylamine Hofmann elimination", "C=C1CCCCC1=O")
    for s, anti in [("O=C1O[C@@H]2[C@@H](Br)CC[C@H]1C2", True),
                    ("O=C1O[C@@H]2[C@H](Br)CC[C@H]1C2", False)]:
        check("17.9", "anti", (s, "BrC[CH2][#1]"), anti)
    check("17.10", "chair", "CC(C)(C)[C@H]1CC[C@@H](Br)[C@@H](C(=O)O)C1", [e, a, e])

    check("18.1", "carbon signals", "Oc1ccc(F)cc1", 4)
    check("18.2", "nominal mass", "CC1(C)OC(c2ccccc2)=CC1=O", 188)
    check("18.2", "integrals", "CC1(C)OC(c2ccccc2)=CC1=O", [1, 2, 3, 6])
    check("18.3", "integrals", "COC(=O)C(C)(C)C", [3, 9])
    check("18.3", "carbon signals", "CCOC(=O)CC(C)=O", 6)
    check("18.4", "nominal mass", "ClCSCCCC#N", 149)
    check("18.4", "H range", ("ClCSCCCC#N", 1, 4.6), True)
    check("18.5", "H range", ("O=C1CCC(CO)O1", 5, 3.6), True)
    check("18.5", "H range", ("O=C1CCC(O)CO1", 6, 4.1), True)
    check("18.6", "C range", ("FCC(O[2H])(O[2H])C(=O)[O-]", 2, 83.5), True)
    check("18.6", "C range", ("FCC(=O)C(=O)[O-]", 2, 83.5), False)
    check("18.7", "nominal mass", "NC(Cc1ccc(O)cn1)C(=O)O", 182)
    check("18.7", "carbon signals", "NC(Cc1ccc(O)cn1)C(=O)O", 8)
    spiro = "CC1(C)OC(=O)C2(CC2)C(=O)O1"
    check("18.8", "carbon signals", spiro, 5)
    check("18.8", "nominal mass", spiro, 170)
    check("18.9", "carbon signals", "C#CCC(C)(C)CC(=O)C", 8)
    check("18.10", "carbon signals", "O=CC1=CCCC1(C)C", 7)
    check("18.11", "nominal mass", r"OC/C=C1\CC(C)(C)CCC1", 154)
    check("18.12", "formula", "CP(C)(=O)/C=C/c1ccccc1", "C10H13OP")
    check("18.13", "splitting", ("O=C1CCC1", 3), "quint")
    check("18.14", "C range", ("O=Cc1c(O)ccc(O)c1C#CC(C)=C", 1, 195.6), True)
