"""Selected Clayden checks. Guided steps test inclusion, not preference or mechanism.

Intermediates, donors and spectral structures are supplied. R = Me unless noted.
"""


def cases(check):
    def step(ref, start, operation, product, partner=None):
        check(ref, "guided", (start, [(operation, partner)]), product)
        if operation == "Wittig reaction":
            check(ref, "favored", (start, "Wittig", partner), product)

    malonate = "CCOC(=O)CC(=O)OCC"
    benzylate = ("malonic ester alkylation", "BrCc1ccccc1")
    check("25.2", "guided", (malonate, [benzylate] * 2 + [("LiAlH4 ester reduction", None)] * 2),
          "OCC(Cc1ccccc1)(Cc1ccccc1)CO")
    step("25.2", "CCOC(=O)C1CCCC1=O", "enolate alkylation", "CCOC(=O)C1(CC)CCCC1=O", "CCBr")
    # Generic nitrile reduction models the net change, not the hydrogenation conditions.
    check("25.3", "guided", ("N#CCc1ccccc1", [("nitrile alpha alkylation", "CBr"),
                                              ("nitrile reduction", None)]), "NCC(C)c1ccccc1")
    check("25.4", "candidate", ("CC=O", "RLi", "CCCC[Li]"), "CC(O)CCCC")
    step("25.4", "CC=O", "aldol addition", "CC(O)CC=O", "CC=O")
    step("25.5", "CC(C)C(C)=O", "enamine formation", "CC(C)C(=C)N1CCOCC1", "N1CCOCC1")
    step("25.5", "O1CCN(/C(C(C)C)=C\\CC(C)=O)CC1", "enamine hydrolysis", "CC(C)C(=O)CCC(C)=O")

    # Neutral enols stand in for trapped or metalated intermediates. For 25.7
    # use parent ketones as net alpha-functionalization proxies, RCH2Br = EtBr.
    for ketone, enol, bromide, ethylated in [
        ("O=C1CC(C)CCC1", "OC1=CC(C)CCC1", "O=C1C(Br)C(C)CCC1", "O=C1C(CC)C(C)CCC1"),
        ("CC(C)C(C)=O", "CC(C)=C(O)C", "CC(C)(Br)C(C)=O", "CC(C)(CC)C(C)=O"),
        ("O=C1C=C(C)CC1", "OC1=CCC(C)=C1", "O=C1C=C(C)CC1Br", "O=C1C=C(C)CC1CC"),
    ]:
        check("25.6", "tautomer inclusion", ketone, enol)
        step("25.7", ketone, "ketone alpha bromination", bromide)
        step("25.7", ketone, "enolate alkylation", ethylated, "CCBr")
    step("25.8", "CCCC=O", "imine formation", "CCC/C=N/C1CCCCC1", "NC1CCCCC1")
    # C-centred aza-enolate contributor, then the independently supplied imine.
    check("25.9", "arrows", ("BrCCCC.[CH-](CC)/C=N/C1CCCCC1", "SN2"), [(5, 1, 2), ((1, 0), 0, 2)])
    step("25.9", "CCC(CCCC)/C=N/C1CCCCC1", "imine hydrolysis", "CCC(CCCC)C=O")
    step("25.10", "CCCC=O", "aldol addition", "CCCC(O)C(CC)C=O", "CCCC=O")
    check("25.11", "guided", (malonate, [("malonic ester alkylation", "BrCCCBr"),
                                         ("four-membered enolate closure", None),
                                         ("ester hydrolysis", None), ("ester hydrolysis", None),
                                         ("malonic acid derivative decarboxylation", None)]), "O=C(O)C1CCC1")
    # Supply the ring-opened acid; test the net CO2 loss and the drawn enol.
    step("25.12", "CC(=O)C(CCBr)C(=O)O", "beta-keto acid decarboxylation", "CC(=O)CCCBr")
    check("25.12", "tautomer inclusion", "CC(=O)CCCBr", "C/C(O)=C\\CCBr")
    step("25.13", "CN1CCCCCC1=O", "enolate alkylation", "CN1CCCCC(CC)C1=O", "CCBr")

    # C-centred nitronate contributor; the acetate elimination is not tested.
    check("26.2", "arrows", ("CCC=O.[CH2-][N+](=O)[O-]", "carbonyl addition"),
          [(4, 2, 2), ((2, 3), 3, 2)])
    condensation = [("aldol addition", "O=Cc1ccccc1"), ("aldol dehydration", None)]
    check("26.3", "guided", ("O=C1CCCCC1", condensation * 2), "O=C1/C(=C/c2ccccc2)CCC/C1=C\\c1ccccc1")
    phosphonium = "[P+](c1ccccc1)(c1ccccc1)c1ccccc1"
    formyl = "O=C[CH-]" + phosphonium
    step("26.3", "O=Cc1ccccc1", "Wittig reaction", "O=C/C=C/c1ccccc1", formyl)
    # Each donor/acceptor pairing separately; geometry follows the drawings.
    for donor in ("C(C)C", "C(C)CC"):
        for acceptor in ("C(C)C", "C(C)CC"):
            check("26.4", "guided", ("O=CC" + donor, [("aldol addition", "O=CC" + acceptor),
                                                      ("aldol dehydration", None)]),
                  f"O=C/C({donor})=C\\C{acceptor}")
    # Net aldol alternative to phosphonate olefination, omitting silyl trapping.
    check("26.5", "guided", ("CCC(C)=O", [("aldol addition", "CCC=O"), ("aldol dehydration", None)]),
          "CCC(=O)/C=C/CC")
    step("26.6", "CC(C)C(=O)c1ccccc1", "aldol addition", "OCC(C)(C)C(=O)c1ccccc1", "C=O")
    for ester in ("CN1CC(C(=O)OCC)C(=O)C1", "CN1CCC(=O)C1C(=O)OCC"):
        check("26.7", "guided", (ester, [("ester hydrolysis", None), ("beta-keto acid decarboxylation", None)]),
              "CN1CCC(=O)C1")
    step("26.8", "CCC=O", "aldol addition", "CCC(O)C(C)C=O", "CCC=O")
    step("26.9", "CC(=O)c1ccccc1O", "phenol acylation with acid chloride",
         "CC(=O)c1ccccc1OC(=O)c1ccccc1", "O=C(Cl)c1ccccc1")
    check("26.9", "formula", "Oc1ccccc1C(=O)CC(=O)c1ccccc1", "C15H12O3")
    # Two enolizable esters: uncontrolled connectivity proxy. Test the
    # solution's preformed ester enolate / acid chloride route separately.
    step("26.10", "CCCC(=O)OCC", "Claisen condensation", "CCC(C(=O)OCC)C(=O)C1CCCCC1", "CCOC(=O)C1CCCCC1")
    step("26.10", "CCCC(=O)OCC", "ester enolate acylation", "CCC(C(=O)OCC)C(=O)C1CCCCC1", "O=C(Cl)C1CCCCC1")
    step("26.11", "CC(C)C=O", "enamine formation", "CC(C)=CN1CCCC1", "N1CCCC1")
    aldehyde = "CCOC(=O)CC(C=O)C(=O)OCC"
    step("26.12", "CCOC(=O)CCC(=O)OCC", "Claisen condensation", aldehyde, "CCOC=O")
    check("26.12", "tautomer inclusion", aldehyde, "CCOC(=O)C/C(=C/O)C(=O)OCC")
    acetal = "CCOC(=O)CC(C(OCC)OCC)C(=O)OCC"
    check("26.12", "formula", acetal, "C13H24O6")
    check("26.12", "splitting", (acetal, 7), "d")

    # Potential acceptors only: carbonyl and beta carbons, not facial selectivity.
    check("27.1", "electrophile", "O=C1C=C2CCCCC2(C[S+](C)C)CC1", [1, 3])
    # Atom 3 is the bromine branch; atom 4 is the beta carbon.
    check("27.2", "electrophile", "O=C1C(Br)=CCCC1", [1, 4])
    # Supply the carbanion for MeI displacement and the resulting monomethyl
    # compound for the second alkylation (the guided template takes bromides).
    check("27.3", "arrows", ("CI.[C-]1(CCC2SCCCS2)SCCCS1", "SN2"), [(2, 0, 2), ((0, 1), 1, 2)])
    check("27.3", "guided", ("CC1(SCCCS1)CCC1SCCCS1", [("dithiane alkylation", "BrCC/C=C\\CC"),
                                                       ("dithiane hydrolysis", None), ("dithiane hydrolysis", None)]),
          "CC(=O)CCC(=O)CC/C=C\\CC")
    # Formal methylene-transfer proxy only: no sulfur-ylide mechanism or
    # stereocontrol implied. The cyclopropane drawings leave faces unspecified.
    step("27.4", "CO/C(=C\\c1ccccc1)C(=O)c1ccccc1", "alkene cyclopropanation",
         "COC1(C(=O)c2ccccc2)CC1c1ccccc1")
    z_alkene = "C/C=C\\C(C)C"
    step("27.5", "CC(C)C=O", "Wittig reaction", z_alkene, "C[CH-]" + phosphonium)
    check("27.5", "integrals", z_alkene, [1, 1, 1, 3, 6])
    enal = "COC(=O)CCCCC/C=C/C=O"
    step("27.6", "COC(=O)CCCCCC=O", "Wittig reaction", enal, formyl)
    step("27.6", enal, "Wittig reaction", "COC(=O)CCCCC/C=C/C=C\\CC", "CC[CH-]" + phosphonium)
    check("27.7", "guided", ("c1ccccc1COCCCCCCCC#CC(=O)O", [("Lindlar reduction", None),
                                                            ("benzyl deprotection", None)]),
          "OCCCCCCC/C=C\\C(=O)O")
    step("27.7", "CC(=O)OCCCCCCCC=O", "Wittig reaction", "CC(=O)OCCCCCCC/C=C/C(=O)OC",
         "COC(=O)[CH-]" + phosphonium)
    # R1 = R2 = methyl. Same diastereomer, opposite elimination geometry.
    # Opposed wedges on the zig-zag backbone have matching traversal tags.
    hydroxy_silane = "C[C@@H]([Si](C)(C)C)[C@@H](O)C"
    step("27.8", hydroxy_silane, "basic Peterson elimination", "C/C=C\\C")
    step("27.8", hydroxy_silane, "acidic Peterson elimination", "C/C=C/C")
    sulfone = "S(=O)(=O)c1ccccc1"
    step("27.9", "O=C1CCCC1" + sulfone, "enolate alkylation",
         "O=C1CCCC1(CC(=C)C[Si](C)(C)C)" + sulfone, "CS(=O)(=O)OCC(=C)C[Si](C)(C)C")
    grignard = "C[Si](C)(C)C[Mg]Cl"
    step("27.10", "CCOC(=O)C(=O)Cl", "acid chloride Grignard acyl substitution",
         "CCOC(=O)C(=O)C[Si](C)(C)C", grignard)
    step("27.11", "O=C1C=C(CCCC=O)CCC1", "Wittig reaction",
         "O=C1C=C(CCC/C=C\\C[Si](C)(C)C)CCC1", "C[Si](C)(C)C[CH-]" + phosphonium)
    # Same product as 27.5; test the distinct spectral assignments here.
    check("27.12", "splitting", (z_alkene, 2), "dd")
    check("27.12", "splitting", (z_alkene, 1), "dq")
    check("27.12", "H range", (z_alkene, 3, 2.70), True)
