"""Selected Clayden probes. Guided paths use supplied reagents/intermediates.

Inclusion tests do not rank products or establish mechanisms. Balances supply
both sides and check stoichiometry only, including any indicated workup.
"""


def cases(check):
    def route(ref, start, product, *steps):
        check(ref, "guided", (start, [(s, None) if isinstance(s, str) else s for s in steps]), product)

    # Count the two additions to ethyl acetate separately within one replay.
    route("28.2", "C#Cc1ccccc1", "C/C=C/CCC#Cc1ccccc1", ("acetylide alkylation", "C/C=C/CCBr"))
    isoamyl = "CC(C)CC[Mg]Br"
    route("28.2", "CCOC(C)=O", "CC(C)CCC(C)(O)CCC(C)C",
          ("ester Grignard acyl substitution", isoamyl), ("Grignard addition", isoamyl))

    propionate = "CCC(=O)OCC"
    route("28.3", propionate, "CCC(=O)C(C)(C)C(=O)OCC",
          ("Claisen condensation", propionate), ("enolate alkylation", "CI"))
    # Net carbon skeleton after enamine addition and hydrolysis.
    route("28.3", "CCCC=O", "CCC(C=O)CCC(=O)OC", ("Michael addition", "C=CC(=O)OC"))
    route("28.3", "CCC(C=O)CCC(=O)OC", "CCC(C(OC)OC)CCCO",
          "aldehyde dimethyl acetal formation", "LiAlH4 ester reduction")

    route("28.4", "CCCC(C)=O", "CCCC(=O)C=C1CCCCC1", ("aldol addition", "O=C1CCCCC1"), "aldol dehydration")
    malonate = "CCOC(=O)CC(=O)OCC"
    route("28.4", malonate, "CCOC(=O)C(C(=O)OCC)C(C)(C)CC(C)=O", ("Michael addition", "CC(=O)C=C(C)C"))
    # Desired E enone and observed condensation of cyclopentanone with itself.
    for start, partner, product in [
        ("CC(=O)CCC(C)C", "O=Cc1ccccc1", "CC(C)CCC(=O)/C=C/c1ccccc1"),
        ("O=C1CCCC1", "O=C1CCCC1", "O=C1CCCC1=C1CCCC1"),
    ]:
        route("28.5", start, product, ("aldol addition", partner), "aldol dehydration")
    route("28.5", "COC(=O)C1CCCC1=O", "COC(=O)C1(CCC(C)=O)CCCC1=O", ("Michael addition", "C=CC(C)=O"))

    protected = "Br[Mg]CCC1OCCO1"
    route("28.6", "BrCCC=O", protected, "cyclic acetal protection", "Grignard formation")
    check("28.6", "candidate", ("CC(=O)c1ccc(C)cc1", "Grignard", protected), "Cc1ccc(C(C)(O)CCC2OCCO2)cc1")
    aldehyde = "Cc1ccc(C(C)CCC=O)cc1"
    route("28.6", "Cc1ccc(/C(C)=C\\CC=O)cc1", aldehyde, "alkene hydrogenation")
    route("28.6", aldehyde, "Cc1ccc(C(C)CC/C=C(\\C)C=O)cc1",
          ("Wittig reaction", "O=C[C-](C)[P+](c1ccccc1)(c1ccccc1)c1ccccc1"))
    route("28.7", "CC/C=C/C(=O)OCC", "CC/C=C/C(=O)O", "ester hydrolysis")
    route("28.7", "C/C=C/CBr", "C/C=C/CC(=O)O", "halide to nitrile", "nitrile hydrolysis")
    route("28.7", malonate, "C=CCCC(=O)O", ("malonic ester alkylation", "C=CCBr"),
          "ester hydrolysis", "ester hydrolysis", "malonic acid derivative decarboxylation")
    route("28.8", "O=C1CCCCC1", "C1CCCCC1NC1CCCCC1", ("reductive amination", "NC1CCCCC1"))
    alcohol = "OC(C1CCCCC1)C1CCCCC1"
    check("28.8", "candidate", ("O=CC1CCCCC1", "Grignard", "Br[Mg]C1CCCCC1"), alcohol)
    route("28.8", alcohol, "NC(C1CCCCC1)C1CCCCC1", "alcohol tosylation", "sulfonate to azide", "azide reduction")

    # R = methyl; enolate alkylation models the net enamine sequence.
    route("28.9", "O=C1CCCC1", "CC(=O)CC1CCCC1=O", ("enolate alkylation", "BrCC(C)=O"))
    route("28.9", "CCOC(=O)C1CCCC1=O", "CC(=O)CCC1CCCC1=O",
          ("Michael addition", "C=CC(C)=O"), "ester hydrolysis", "beta-keto acid decarboxylation")
    # The wedge is on methyl. The reacting CH2Br is adjacent to the retained centre.
    route("28.10", "CCC(=O)CC(=O)OCC", "CC[C@@H](C)CCC(=O)CC",
          ("enolate alkylation", "CC[C@@H](C)CBr"), "ester hydrolysis", "beta-keto acid decarboxylation")

    nitro = "[N+](=O)[O-]"
    acid = "HNO3/H2SO4"
    check("29.1", "candidate", ("Cc1cc(C)[nH]c1C", "Br2", None), "Cc1c(Br)c(C)[nH]c1C")
    for product in ("O=[N+]([O-])c1cccc2ncccc12", "O=[N+]([O-])c1cccc2cccnc12"):
        check("29.1", "candidate", ("c1ccc2ncccc2c1", acid, None), product)
    route("29.1", "c1ccsc1", "CC(=O)c1cccs1", "Friedel-Crafts acetylation")
    route("29.1", "Fc1ccc(F)nc1", "COc1ccc(F)cn1", "SNAr methoxylation")

    # Mechanism proxies: carbonate capture after deprotonation, net loss of
    # water on spirocyclization, and HBr loss on rearranging indole alkylation.
    check("29.2", "nucleophile", "[CH2-]c1ccncc1C#N", [0])
    check("29.2", "balanced", (["[CH2-]c1ccncc1C#N", "CCOC(=O)OCC"],
                               ["CCOC(=O)Cc1ccncc1C#N", "CC[O-]"]), True)
    check("29.3", "balanced", (["OC1C=C(CCCc2ccco2)CCC1"], ["o1ccc2c1CCCC21C=CCCC1", "O"]), True)
    check("29.4", "candidate", ("c1ccc(-c2ccccn2)cc1", acid, None), "O=[N+]([O-])c1cccc(-c2ccccn2)c1")
    check("29.5", "balanced", (["c1ccc2[nH]cc(Cc3ccccc3)c2c1", "C=CCBr"],
                               ["c1ccc2[nH]c(Cc3ccccc3)c(CC=C)c2c1", "Br"]), True)
    # The second N captures the proton; include chloride in the salt balance.
    # Mildly acidic pH 6 is an assumed proxy for the preferred protonation site.
    check("29.6", "dominant", ("Clc1ccc2ncnc(N3CCNCC3)c2c1", 6), "Clc1ccc2ncnc(N3CC[NH2+]CC3)c2c1")
    check("29.6", "balanced", (["Clc1ncnc2ccc(Cl)cc12", "N1CCNCC1"],
                               ["Clc1ccc2ncnc(N3CC[NH2+]CC3)c2c1", "[Cl-]"]), True)

    # Use N-propyl from the solution and spectrum, not the Ph label in the
    # question. Its nitro compound is C8H11N3O2, not the printed C8H11N2O3.
    a = f"CCCNc1ccc({nitro})cn1"
    check("29.7", "candidate", ("CCCNc1ccccn1", acid, None), a)
    check("29.7", "integrals", a, [1, 1, 1, 1, 2, 2, 3])
    check("29.7", "equal J", (a, 1), "sext")
    # Follow the solution's 5-amino product; the question puts NH2 at C3.
    route("29.7", f"CCCN(CCC(=O)OCC)c1ccc({nitro})cn1", "CCCN(CCC(=O)O)c1ccc(N)cn1",
          "aromatic nitro reduction", "ester hydrolysis")
    check("29.8", "candidate", ("Cc1nc[nH]c1", acid, None), f"Cc1nc[nH]c1{nitro}")
    route("29.8", f"c1ccccc1/C=C/c1ncn(Cc2ccccc2)c1{nitro}", f"O=C(O)c1ncn(Cc2ccccc2)c1{nitro}",
          "oxidative alkene cleavage")
    # Supply the unsaturated indolizine skeleton and choose R = methyl.
    check("29.9", "aromaticity", "C1=C2C=CC=CN2C=C1", "aromatic")
    check("29.9", "candidate", ("Cc1cc2ccccn2c1", acid, None), f"Cc1c({nitro})c2ccccn2c1")
    # Supply A; only the halogen/lithium exchange is tested.
    route("29.10", "CC(C)=CCc1occc1Br", "CC(C)=CCc1occc1[Li]", "organolithium formation")

    # Supply the imine tautomer of the first condensation intermediate.
    check("30.1", "tautomer inclusion", "Clc1ncccc1N=C1CCCCC1", "Clc1ncccc1NC1=CCCCC1")
    check("30.2", "aromaticity", "CC1=CC(=O)OC2=C1C=CC(O)=C2", "aromatic")
    # The mechanism and final amide in 30.3 require N at the acetyl-bearing
    # ring position, left unlabelled in the question's first two structures.
    check("30.3", "tautomer inclusion", "CC(=O)N1CCC(C=NNc2ccccc2)c2ccccc21",
          "CC(=O)N1CC/C(=C\\NNc2ccccc2)c2ccccc21")
    check("30.4", "candidate", ("COc1ccc(N)cc1NC=O", "NaNO2/HCl", None), "COc1ccc([N+]#N)cc1NC=O")
    check("30.4", "tautomer inclusion", "COC(=O)/C(C)=N\\Nc1ccc(OC)c(NC=O)c1",
          "COC(=O)C(=C)NNc1ccc(OC)c(NC=O)c1")
    # Enumerating the alternative enamines does not predict the pH preference.
    # Use C=N geometry as drawn here and for the oxime, without implying
    # isolation of a single geometrical isomer.
    imine = "CC/C(C)=N\\c1ccccc1C(=O)c1ccccc1"
    route("30.5", "CCC(C)=O", imine, ("imine formation", "Nc1ccccc1C(=O)c1ccccc1"))
    check("30.5", "tautomer inclusion", imine, "CCC(=C)Nc1ccccc1C(=O)c1ccccc1")
    check("30.5", "tautomer inclusion", imine, "C/C=C(C)\\Nc1ccccc1C(=O)c1ccccc1")

    # Cis Ph/H fusion supplied; the wavy side-chain centre remains unspecified.
    fused = "CN1CC[C@]2(c3ccccc3)CC"
    ketone = fused + "C(=O)C(CCC3OCCO3)[C@H]12"
    oxime = fused + "/C(=N\\O)C(CCC3OCCO3)[C@H]12"
    check("30.6", "candidate", (ketone, "NH2OH", None), oxime)
    route("30.6", oxime, fused + "/C(=N\\O)C(CCC=O)[C@H]12", "cyclic acetal deprotection")
    route("30.7", "O=C1CCCCC1", "C1=C(N2CCOCC2)CCCC1", ("enamine formation", "N1CCOCC1"))
    check("30.7", "formula", f"[N-]=[N+]=Nc1ccc({nitro})cc1", "C6H4N4O2")
    check("30.7", "formula", f"C1CCC2N=NN(c3ccc({nitro})cc3)C2(N2CCOCC2)C1", "C16H21N5O3")
    furyl = "CC(=O)c1ccco1"
    enone = "COc1ccccc1/C=C/C(=O)c1ccco1"
    route("30.8", furyl, enone, ("aldol addition", "COc1ccccc1C=O"), "aldol dehydration")
    route("30.8", furyl, "O=C(c1ccco1)CC(c1ccccc1OC)CC(=O)c1ccco1", ("Michael addition", enone))
    route("30.9", "Nc1ccccc1", "COC(=O)c1[nH]c2cc(OC)c(OC)cc2c1CCNc1ccccc1",
          ("amine alkylation", "COC(=O)c1[nH]c2cc(OC)c(OC)cc2c1CCCl"))
    # Net alkylation proxy for enamine capture and hydrolysis, then cyclization.
    acetophenone = "CC(=O)c1ccccc1"
    route("30.10", acetophenone, "Cc1ccc(-c2ccccc2)s1", ("enolate alkylation", "CC(=O)CBr"), "Paal-Knorr thiophene")
    route("30.10", acetophenone, "BrCC(=O)c1ccccc1", "ketone alpha bromination")
