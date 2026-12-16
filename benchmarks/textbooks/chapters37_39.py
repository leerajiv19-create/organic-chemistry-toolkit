"""Selected Clayden solution probes, PDF pp. 429–476.

Guided paths supply operations and partners. Candidate inclusion is not
selectivity. Balance checks supply both sides (including inferred byproducts)
and test atom/charge accounting only. Site and spectral checks supply structures.
"""


def cases(check):
    def route(ref, start, product, *steps):
        check(ref, "guided", (start, [(s, None) if isinstance(s, str) else s for s in steps]), product)

    # Four electrons and four silylations, including the two methoxide traps.
    # Norbornene face information omitted for stoichiometry.
    check("37.1", "balanced", (
        ["C1=CC2C(C(=O)OC)C(C(=O)OC)C1C2", ("[Na]", 4), ("C[Si](C)(C)Cl", 4)],
        ["C1=CC2C3C(C1C2)C(O[Si](C)(C)C)=C3O[Si](C)(C)C", ("CO[Si](C)(C)C", 2),
         ("[Na+]", 4), ("[Cl-]", 4)]), True)
    # Acrylate acceptor sites; balance tracks transfer of chloride and loss of nitrogen.
    check("37.2", "electrophile", "C=CC(=O)OC", [0, 2])
    check("37.2", "balanced", (["Clc1ccc([N+]#N)cc1", "[Cl-]", "C=CC(=O)OC"],
                                ["Clc1ccc(CC(Cl)C(=O)OC)cc1", "N#N"]), True)

    # Supply the radical after abstraction. Check both closures after H transfer,
    # without scoring the relative rates of 6-endo versus 5-exo.
    radical = "C=CCCC[C](C#N)C(=O)OCC"
    route("37.3", radical, "CCOC(=O)C1(C#N)CCCCC1", "6-endo radical cyclization")
    route("37.3", radical, "CCOC(=O)C1(C#N)CCCC1C", "5-exo radical cyclization")
    # Separate brominations followed by the first external substitution.
    route("37.4", "Cc1cc2nccnc2cc1C", "BrCc1cc2nccnc2cc1CBr",
          "benzylic methyl bromination", "benzylic methyl bromination")
    check("37.4", "candidate", ("BrCc1cc2nccnc2cc1CBr", "NaOH", None), "OCc1cc2nccnc2cc1CBr")
    # Net tin chain, not the relative configuration or conformation of the bridge.
    check("37.5", "balanced", (
        ["O=C1C=CCC(C(=O)OC)(CC(Br)=C)C1", "CCCC[SnH](CCCC)CCCC"],
        ["O=C1CC2CC(C1)(C(=O)OC)CC2=C", "CCCC[Sn](Br)(CCCC)CCCC"]), True)
    # Explicit allylic H; chlorine is supplied after C–Cl homolysis.
    check("37.6", "arrows", ("[H]CC(C)=C.[Cl]", "radical abstraction"),
          [(5, (0, 5), 1), ((1, 0), (0, 5), 1), ((1, 0), 1, 1)])
    check("37.6", "balanced", (["C=C(C)C", "C=C(C)CCl"], ["C=C(C)CCC(C)=C", "Cl"]), True)

    styrene, aldehyde = "C=Cc1ccc(Cl)cc1", "O=Cc1ccc(Cl)cc1"
    for s, mass in [(styrene, 138), (aldehyde, 140)]:
        check("37.7", "nominal mass", s, mass)
        check("37.7", "aromatic H", s, 4)
    check("37.7", "H range", (styrene, 1, 6.5), True)
    check("37.7", "H range", (aldehyde, 1, 9.9), True)
    check("37.7", "integrals", aldehyde, [1, 2, 2])
    # Radical chlorination proxy for C only: no hypochlorite, ESR or temperature model.
    check("37.8", "candidate", ("CC1CC1", "Cl2/hv", None), "ClCC1CC1")
    # Supply the protected bicyclic skeleton; no bridge stereo or choice of hydrolysis conditions.
    route("37.9", "O=C(C(F)(F)F)N1C2CCC1C(c1ccc(Cl)nc1)C2",
          "N1C2CCC1C(c1ccc(Cl)nc1)C2", "amide hydrolysis")
    route("37.10", "C=CC=C", "O=C(O)C1CC=CCC1", ("Diels-Alder", "C=CC(=O)O"))
    # Open aldehyde branch after hydrolysis. One trans series as drawn; the
    # variable acetal centre has already disappeared. Check retained geometry.
    route("37.11", "CC(C)[C@H](O)[C@H](C)CC=O", "CC(C)[C@H]1[C@H](C)CC(=O)O1",
          "Jones aldehyde oxidation", "gamma lactonization")
    route("37.12", "CC(C)=CC(=O)O", "BrCC(CBr)=CC(=O)O", "allylic bromination", "allylic bromination")
    lactone = "O=C1C=C(CBr)CO1"
    check("37.12", "integrals", lactone, [1, 2, 2])
    # Follow the explicit S443 labels (CH2Br 5.00, ring OCH2 4.18)
    # despite the unusual ordering; the question lists the peaks unassigned.
    for atom, ppm in [(2, 6.18), (4, 5.00), (6, 4.18)]:
        check("37.12", "H range", (lactone, atom, ppm), True)
    check("37.12", "splitting", (lactone, 2), "s")

    # Net generation and capture of dibromocarbene; include conjugate acid and bromide.
    check("38.1", "balanced", (["C1=CCCCC1", "BrC(Br)Br", "CC(C)(C)[O-]"],
                                ["BrC1(Br)C2CCCCC12", "CC(C)(C)O", "[Br-]"]), True)
    # Intramolecular diazo decomposition and capture: connectivity, not tether facial bias.
    route("38.2", "CC1(CC(=O)C(=[N+]=[N-])C(=O)OC)CCCCC1=C",
          "CC12CCCCC13CC3(C(=O)OC)C(=O)C2",
          "tethered diazo cyclopropanation")
    # First methylene transfer only. Inclusion does not rule out the other double bond.
    route("38.3", "COC1=CCC(C)=CC1", "COC12CC1CC(C)=CC2", "alkene cyclopropanation")
    # Supply ring-contracted ketene. Both carbonyls are electrophilic; no preference tested.
    check("38.4", "electrophile", "O=C=C1CC(C)(C)CC1=O", [1, 8])
    # Formal acetylide intermediate in the stepwise drawing, not a claim about base strength.
    route("38.5", "C#CC(C)(C)Cl", "[C-]#CC(C)(C)Cl", "terminal acetylide formation")
    # RDKit drops E geometry in a seven-membered ring. Check the trans fusion
    # explicitly on trapping; the unlabelled wedge at the top junction is H
    # by atom count. One drawn enantiomer, no prediction of the large coupling.
    alkene = "COC1C=CCCCC1"
    check("38.6", "formula", alkene, "C8H14O")
    check("38.6", "H range", (alkene, 0, 3.50), True)
    check("38.6", "H range", (alkene, 2, 4.20), True)
    route("38.6", "C=C(C)C(C)=C", "CO[C@@H]1[C@H]2CC(C)=C(C)C[C@@H]2CCCC1",
          ("Diels-Alder", "CO[C@@H]1/C=C/CCCC1"))
    # One enantiomer of the trans ester; physical retention, independent of CIP names.
    route("38.7", "CCOC(=O)[C@H]1C[C@@H]1c1ccccc1", "N[C@H]1C[C@@H]1c1ccccc1",
          "ester ammonolysis", "Hofmann rearrangement")
    ring = "C1C([Si](C)(C)C)=C1[Si](C)(C)C"
    route("38.8", "COC(=O)" + ring, "ClC(=O)" + ring, "ester hydrolysis", "acid chloride formation")
    # R = Me. Supply A; chloroform provides the extra carbon and two of its chlorines.
    check("38.9", "balanced", (["C=C1CN(C)C1=O", "ClC(Cl)Cl", "[OH-]"],
                                ["ClC1(Cl)CC12CN(C)C2=O", "O", "[Cl-]"]), True)
    # Neutral enol proxy for the kinetic enolate before silylation.
    check("38.10", "tautomer inclusion", "O=C1C=CCCC1", "OC1=CCCC=C1")
    check("38.10", "electrophile", "O=C1C(Cl)=CCCC=C1", [1, 4, 7])
    # One trans cyclohexanol enantiomer as drawn, then its E homodimer.
    alcohol = "O[C@H]1[C@H](CC=C)CCCC1"
    route("38.11", "C=CC[Mg]Br", alcohol, ("Grignard epoxide opening", "C1CC[C@H]2O[C@H]2C1"))
    route("38.11", alcohol, "O[C@H]1[C@H](C/C=C/C[C@H]2[C@H](O)CCCC2)CCCC1",
          ("terminal alkene metathesis", alcohol))
    # Supply the Curtius intermediate; complementary sites for urea formation.
    check("38.12", "nucleophile", "Nc1ccccc1N=C=O", [0])
    check("38.12", "electrophile", "Nc1ccccc1N=C=O", [8])
    # Include decarboxylation and loss of both remaining chlorides on workup.
    check("38.13", "balanced", (["Cc1ccc(C)[nH]1", "O=C([O-])C(Cl)(Cl)Cl", "[OH-]"],
                                 ["Cc1ccc(Cl)c(C)n1", "O=C=O", ("[Cl-]", 2), "O"]), True)

    # Path 1: original ester oxygen becomes phenolic, unlike aromatic substitution.
    # Neutral workup. This label alone cannot distinguish the ketene route.
    route("39.1", "O=C1Cc2cc([N+](=O)[O-])ccc2[18O]1",
          "O=C(O)Cc1cc([N+](=O)[O-])ccc1[18OH]", "lactone hydrolysis")
    # Two principal locations for each charge, not isotope statistics or racemization.
    for ion in ["CC(C)(C)C1C[CH+]C=CC1", "CC(=[18O])[O-]"]:
        check("39.2", "resonance count", ion, 2)
    # X = H, anti migration of phenyl. This does not infer kinetics from rho.
    route("39.3", "C/C(=N\\O)c1ccccc1", "CC(=O)Nc1ccccc1", "Beckmann rearrangement")
    check("39.4", "acid order", ["CCS", "CCO"], True)
    check("39.4", "arrows", ("O=C(SCC)C(F)(F)F.[OH-]", "carbonyl addition"),
          [(9, 1, 2), ((1, 0), 0, 2)])
    # Ar = Ph. Supply the protonated carbodiimide, then account for both amines.
    check("39.5", "electrophile", "c1ccccc1[NH+]=C=Nc1ccccc1", [7])
    check("39.5", "balanced", (["c1ccccc1N=C=Nc1ccccc1", ("O", 2)], [("Nc1ccccc1", 2), "O=C=O"]), True)
    # X = H. Supply SN2 for the primary substrate; products alone cannot assign kinetics.
    check("39.6", "arrows", ("ClCc1ccccc1.[OH-]", "SN2"), [(8, 1, 2), ((1, 0), 0, 2)])
    for s, product in [("ClCc1ccccc1", "OCc1ccccc1"), ("ClC(c1ccccc1)c1ccccc1", "OC(c1ccccc1)c1ccccc1")]:
        check("39.6", "candidate", (s, "NaOH", None), product)
    route("39.7", "O=C(Cl)c1ccc([N+](=O)[O-])cc1", "COC(=O)c1ccc([N+](=O)[O-])cc1",
          "acid chloride to methyl ester")
    # Alternative O-protonation path after opening: site of water addition.
    check("39.8", "electrophile", "O[N+](=Cc1ccccc1)C(C)(C)C", [2])
    # Oxygen attack hypothesis and direct ring methylation comparator; no isotope scrambling.
    check("39.9", "nucleophile", "COc1ccccc1", [1])
    check("39.9", "candidate", ("COc1ccccc1", "CH3Cl/AlCl3", None), "COc1ccc(C)cc1")
    # Use the tabulated conjugate-acid pKas to derive dominant forms at pH 5.5.
    # No pKa overrides or Hammett fit; nitro formal charges preclude this API.
    for s, expected in [("n1ccccc1", "n1ccccc1"), ("Clc1cccnc1", "Clc1cccnc1"),
                        ("Cc1cccnc1", "Cc1ccc[nH+]c1"), ("Cc1ccncc1", "Cc1cc[nH+]cc1"),
                        ("COc1cccnc1", "COc1cccnc1"), ("COc1ccncc1", "COc1cc[nH+]cc1")]:
        check("39.10", "dominant", (s, 5.5), expected)
    # Ar = Ph. Carbon protonation site in the carbanionic resonance contributor,
    # and the electrophilic benzhydryl site; acetate capture is not tested.
    check("39.11", "nucleophile", "[C-](c1ccccc1)(c1ccccc1)[N+]#N", [0])
    check("39.11", "electrophile", "[CH+](c1ccccc1)c1ccccc1", [0])
    # Initial dibromide; omit stereo at the new centre as both feed the oxyallyl ion.
    check("39.12", "connectivity", ("C[C@H]1CC(=O)C(=C(C)C)CC1", "Br2", None),
          "CC1CC(=O)C(Br)(C(Br)(C)C)CC1")
    # Ar = Ph, then the self-addition branch and salicylaldehyde O-alkylation.
    # Neutral halohydrins stand for alkoxides before intramolecular substitution.
    ketone = "ClCC(=O)c1ccccc1"
    for partner, product in [("O=Cc1ccccc1", "O=C(c1ccccc1)C1OC1c1ccccc1"),
                             (ketone, "O=C(c1ccccc1)C1OC1(CCl)c1ccccc1")]:
        route("39.13", ketone, product, ("aldol addition", partner), "halohydrin closure")
    route("39.13", "O=Cc1ccccc1O", "O=Cc1ccccc1OCC(=O)c1ccccc1", ("phenol Williamson synthesis", ketone))
    # R = Me for the proposed stereochemical tracer. Test direct substitution
    # with spatial inversion, not the competing elimination/addition pathway.
    check("39.14", "candidate", ("O=C(c1ccccc1)CCCl", "NaCN", None), "O=C(c1ccccc1)CCC#N")
    check("39.14", "candidate", ("O=C(c1ccccc1)C[C@@H](C)Cl", "NaCN", None),
          "O=C(c1ccccc1)C[C@H](C)C#N")
