"""Selected Clayden checks. Intermediates and spectral structures are supplied.

Balances test net stoichiometry only. Product inclusion does not score preference.
"""


def cases(check):
    def step(ref, start, operation, product, partner=None):
        check(ref, "guided", (start, [(operation, partner)]), product)

    def sequence(ref, start, operations, product):
        check(ref, "guided", (start, [(op, None) for op in operations]), product)

    check("22.1", "nucleophile", "Pc1ccccc1", [0])
    check("22.1", "balanced", (["Pc1ccccc1", "C=CC#N", "C=CC#N"],
                               ["N#CCCP(CCC#N)c1ccccc1"]), True)
    check("22.2", "candidate", ("CC(=O)C=C", "HCl", None), "CC(=O)CCCl")
    check("22.2", "candidate", ("CC(=O)CCCl", "Grignard", "CC[Mg]Br"), "CCC(C)(O)CCCl")
    enone = "CC(=O)C=C(C)C"
    check("22.3", "candidate", (enone, "LiAlH4", None), "CC(O)C=C(C)C")
    check("22.4", "balanced", ([enone, "c1ccccc1"], ["CC(=O)CC(C)(C)c1ccccc1"]), True)

    aldehyde = "CN(C)CCOc1ccc(C=O)cc1"
    check("22.5", "formula", aldehyde, "C11H15NO2")
    check("22.5", "carbon signals", aldehyde, 8)
    check("22.5", "integrals", aldehyde, [1, 2, 2, 2, 2, 6])
    check("22.5", "H range", (aldehyde, 4, 4.20), True)
    check("22.5", "C range", (aldehyde, 6, 164), True)
    for atom in (3, 4):
        check("22.5", "splitting", (aldehyde, atom), "t")
    check("22.6", "balanced", (["CCOC(=O)CC(=O)c1c(F)c(F)c(F)c(F)c1F", "CN1CCNCC1"],
                               ["CCOC(=O)CC(=O)c1c(F)c(F)c(N2CCN(C)CC2)c(F)c1F", "F"]), True)
    # Ammonia as the R=H limit of the amine series. No match on a negative
    # control would be inconclusive when the template excludes chloropyridines.
    for substrate, product in [("Clc1ccccn1", "Nc1ccccn1"), ("Clc1ccncc1", "Nc1ccncc1")]:
        step("22.7", substrate, "SNAr amination", product)
    check("22.7", "guided exclusion", ("Clc1cccnc1", [("SNAr amination", None)]), True)
    check("22.8", "candidate", ("COc1ccc(C)cc1", "HNO3/H2SO4", None),
          "COc1c([N+](=O)[O-])cc(C)cc1")
    sequence("22.8", "COc1c([N+](=O)[O-])cc(C)cc1",
             ["aromatic nitro reduction", "aniline diazotization", "Sandmeyer cyanation"],
             "COc1c(C#N)cc(C)cc1")
    check("22.9", "candidate", ("Cc1cc(Br)c([N+](=O)[O-])cc1N", "NaCN", None),
          "Cc1cc(C#N)c([N+](=O)[O-])cc1N")
    check("22.10", "candidate", ("O=C1C=CCC1", "NaBH4", None), "O=C1CCCC1")
    check("22.10", "candidate", ("O=C1CCCC1", "NaBH4", None), "OC1CCCC1")
    check("22.10", "blocked", ("OC1C=CCC1", "NaBH4", None), True)
    enol = "CC(=O)SC/C=C\\O"
    check("22.11", "formula", enol, "C5H8O2S")
    check("22.11", "integrals", enol, [1, 1, 1, 2, 3])
    check("22.11", "splitting", (enol, 4), "d")
    check("22.11", "C range", (enol, 5, 99.3), True)
    check("22.11", "H range", (enol, 4, 3.58), True)
    check("22.11", "H range", (enol, 7, 7.67), True)
    for atom, splitting in [(5, "td"), (6, "t"), (7, "d")]:
        check("22.11", "splitting", (enol, atom), splitting)

    # Birch candidates with a proton donor assumed.
    check("23.3", "candidate", ("O1CCc2c1cc(OC)cc2", "Na/NH3", None), "O1CCC2=C1CC(OC)=CC2")
    check("23.3", "candidate", ("O=C1CCCc2ccc(OC)cc21", "Na/NH3", None), "O=C1CCCC2=CCC(OC)=CC21")
    sequence("23.4", "CCOC(=O)C1CCC(=O)CC1",
             ["cyclic ketal protection", "LiAlH4 ester reduction", "cyclic ketal deprotection"],
             "OCC1CCC(=O)CC1")
    step("23.5", "O=C(O)C(=O)Cc1ccccc1[N+](=O)[O-]", "cyclic ketal protection",
         "O=C(O)C1(Cc2ccccc2[N+](=O)[O-])OCCO1")
    sequence("23.5", "O=C1Nc2ccccc2CC12OCCO2",
             ["LiAlH4 amide reduction", "cyclic ketal deprotection"], "O=C1CNc2ccccc2C1")
    sequence("23.6", "COC(OC)CCNCCCC(OC)OC", ["dimethyl acetal hydrolysis"] * 2, "O=CCCNCCCC=O")
    # Only ketal placement, not the subsequent facial selectivity.
    step("23.7", "CC12CCC(=O)C=C1CCCC2=O", "cyclic ketal protection",
         "CC12CCC(=O)C=C1CCCC23OCCO3")
    diamine = "NC(C)(C)CN"
    step("23.8", diamine, "Boc amine protection", "NC(C)(C)CNC(=O)OC(C)(C)C")
    sequence("23.8", diamine, ["Cbz amine protection", "Boc amine protection", "Cbz amine deprotection"],
             "NCC(C)(C)NC(=O)OC(C)(C)C")

    # The scheme switches Me to Et; use the ester drawn immediately before reduction.
    check("24.1", "candidate", ("CCOC(=O)CCN1CCCCC1", "LiAlH4", None), "OCCCN1CCCCC1")
    check("24.2", "candidate", ("O=C1C=CC2(CCCC2)CC1", "RLi", "C[Li]"), "CC1(O)C=CC2(CCCC2)CC1")
    sequence("24.3", "Cc1ccccc1C", ["aromatic bromination"] * 2, "Cc1cc(Br)c(Br)cc1C")
    sequence("24.3", "Cc1ccccc1C", ["benzylic methyl bromination"] * 2, "BrCc1ccccc1CBr")
    check("24.4", "candidate", ("c1ccc2c(c1)Cc1ccccc1-2", "HNO3/H2SO4", None),
          "c1ccc2c(c1)Cc1cc([N+](=O)[O-])ccc1-2")
    # R=Me; both amines can condense, but only the second imine is hydrolysed back.
    step("24.5", "CC=O", "imine formation", "CC=NCCc1ccc(OC)c(OC)c1", "NCCc1ccc(OC)c(OC)c1")
    step("24.5", "CC=NCCc1ccc(OC)cc1", "imine hydrolysis", "NCCc1ccc(OC)cc1")
    # Neutral acid representation after workup.
    step("24.6", "O=C(O)CCC(=O)c1ccc(Br)cc1", "Wolff-Kishner reduction", "O=C(O)CCCc1ccc(Br)cc1")
    # Two deprotonations, omitting spectator lithium ions.
    check("24.7", "balanced", (["COCOc1c(C)c2c(cc1)OCO2", "CCC[CH2-]", "CCC[CH2-]"],
                               ["COCOc1c([CH2-])c2c(c[c-]1)OCO2", "CCCC", "CCCC"]), True)
    check("24.8", "base sites", "OCc1cccnc1", [6])
    check("24.9", "balanced", (["C=C(C(=O)O)CC(=O)c1ccc(-c2ccc(Cl)cc2)cc1", "Sc1ccccc1"],
                               ["O=C(O)C(CSc1ccccc1)CC(=O)c1ccc(-c2ccc(Cl)cc2)cc1"]), True)
    check("24.10", "balanced", (["COc1c(CCC)c([O-])ccc1", "N#Cc1ccccc1F"],
                                ["COc1c(CCC)c(Oc2ccccc2C#N)ccc1", "[F-]"]), True)
