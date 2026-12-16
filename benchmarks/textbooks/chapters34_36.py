"""Selected Clayden checks, keyed to the solution PDF through phase2-index.

Guided steps start at the indicated intermediate and test inclusion only.
Where only relative stereo is given, a tagged structure represents one hand;
untagged structures test the drawn constitution without assigning stereo.
Balances supply both structures: they test atom accounting, not bond changes.
Symmetry probes supply the electron count and mode, not orbital geometry.
"""


def cases(check):
    def route(ref, start, product, *steps):
        check(ref, "guided", (start, [(s, None) if isinstance(s, str) else s for s in steps]), product)

    # 34.2-3: extent of conjugation, not rates, tether geometry or endo bias.
    # The second tether puts the arene in conjugation with the vinyl ketone.
    check("34.2", "conjugated spans", "C=CC(=C)CCCCC(=O)C=C", [4, 4])
    check("34.2", "conjugated spans", "C=CC(=C)CCc1ccccc1C(=O)C=C", [4, 10])
    # Both carbonyls and their singly bonded oxygens flank the same pi system.
    check("34.3", "conjugated spans", "C/C=C/C=C/COC(=O)/C=C(\\C(=O)O)C", [4, 8])

    # First adduct: use the product wedges on PDF 380. Junction H and
    # benzyloxyethyl are dashed, hydroxymethyl projects toward the viewer.
    route("34.4", "C=C/C=C/CO", "O=C1C=C(OC)C(=O)[C@]2(CCOCc3ccccc3)[C@H]1CC=C[C@@H]2CO",
          ("Diels-Alder", "O=C1C=C(OC)C(=O)C(CCOCc2ccccc2)=C1"))
    route("34.5", "C=C(C)C=C", "CC1=CCC(C=O)CC1", ("Diels-Alder", "C=CC=O"))
    route("34.5", "CC(=O)CC1(C#N)CC=C(C)CC1", "CC(=O)CC1(C=O)CC=C(C)CC1",
          "DIBAL-H nitrile reduction")

    # Supply the cis isoxazoline. Test the depicted imine reduction before
    # N-O cleavage; the new phenyl substituent is cis to both methyls.
    check("34.6", "allowed", ("cycloaddition", 6, "thermal", 0), True)
    route("34.6", "C[C@H]1[C@@H](C)C(c2ccccc2)=NO1",
          "C[C@H]1[C@@H](C)[C@@H](c2ccccc2)NO1", "imine reduction")
    # One hand of the piperidine after N-O cleavage; alcohol stereo erased.
    route("34.7", "N1CCCC[C@H]1CC(O)/C=C/c1ccccc1",
          "N1CCCC[C@H]1CC(=O)/C=C/c1ccccc1", "allylic alcohol oxidation")
    check("34.8", "tautomer inclusion", "CC1=CCC(=O)CC1", "CC1=CC=C(O)CC1")
    check("34.8", "balanced", (["COC(=O)C1=CC=COC1=O", "CC1=CCC(=O)CC1"],
                               ["COC(=O)C1=CC=CC2(C)CCC(=O)CC12", "O=C=O"]), True)
    # Supply the charge-separated resonance contributor, not neutral thiotropone.
    check("34.10", "aromatic atoms", "[S-][C+]1C=CC=CC=C1", list(range(1, 8)))
    check("34.10", "allowed", ("cycloaddition", 10, "thermal", 0), True)
    route("34.11", "C=C/C=C/CCCC(O)C=C", "C=C/C=C/CCCC(=O)C=C", "Jones secondary alcohol oxidation")
    # Net ketene trapping with dihydropyran; include the ammonium salt.
    # Orthogonal approach modeled as antarafacial on the ketene component.
    check("34.12", "allowed", ("cycloaddition", 4, "thermal", 1), True)
    check("34.12", "balanced", (["C=C(C)CCCCC(=O)Cl", "O1C=CCCC1", "CCN(CC)CC"],
                                ["C=C(C)CCCC1C(=O)C2CCCOC12", "CC[NH+](CC)CC", "[Cl-]"]), True)

    route("35.1", "CC1(C)CCC=C1C=O", "CC1(C)CCC=C1C(=O)C=C",
          ("Grignard addition", "C=C[Mg]Br"), "allylic alcohol oxidation")
    route("35.1", "O=C1CCC2=C1C(C)(C)CC2", "O=C1CC[C@@]2(C)CCC(C)(C)[C@@H]12",
          "conjugate methyl addition")
    # Cross-conjugation in the supplied Nazarov precursor.
    check("35.3", "conjugated spans", "CC(C)=CC(=O)C1=CCCC1", [6])
    check("35.3", "motion", ("electrocyclic", 4, "thermal"), "conrotatory")
    check("35.4", "aromaticity", "[CH-]1C=CC=C1", "aromatic")
    check("35.4", "allowed", ("sigmatropic", 6, "thermal", 0), True)
    # Trans cyclobutene after extrusion. Separate E,E inclusion from
    # the two terminal vinyl doublets; neither check estimates J values.
    diene = "CC(=O)O/C=C/C=C/Sc1ccccc1"
    route("35.5", "CC(=O)O[C@H]1C=C[C@@H]1Sc1ccccc1", diene, "4pi ring opening")
    check("35.5", "vinyl doublets", diene, 2)
    # Supply the central carbanion. Delocalization proxy only, not planarity.
    check("35.6", "conjugated spans", "c1ccccc1/C=N/[C-](c1ccccc1)/N=C/c1ccccc1", [23])
    check("35.6", "motion", ("electrocyclic", 6, "thermal"), "disrotatory")
    check("35.7", "motion", ("electrocyclic", 8, "photochemical"), "disrotatory")
    check("35.7", "motion", ("electrocyclic", 6, "thermal"), "disrotatory")
    route("35.7", "CCOC(=O)N1C=CC=CC=CC=C1", "CCOC(=O)N1C=C[C@H]2C=CC=C[C@@H]12",
          "thermal 6pi closure")
    # Symmetry consequence of cis phenyls in the aziridine versus trans
    # phenyls and cis esters in the pyrrolidine. Ignore nitrogen inversion.
    check("35.8", "motion", ("electrocyclic", 4, "thermal"), "conrotatory")
    check("35.8", "meso", "c1ccccc1N1[C@H](c2ccccc2)[C@@H]1c1ccccc1", True)
    check("35.8", "meso", "c1ccccc1N1[C@H](c2ccccc2)[C@H](C(=O)OCC)[C@H](C(=O)OCC)[C@H]1c1ccccc1", False)
    # Chiral cis junction is the basis of the methylene nonequivalence.
    check("35.9", "meso", "CN1c2ccccc2[C@H]2Cc3ccccc3[C@@H]12", False)
    check("35.9", "motion", ("electrocyclic", 6, "thermal"), "disrotatory")
    check("35.10", "allowed", ("cycloaddition", 4, "photochemical", 0), True)
    # Untagged photoadduct tests constitution only, not the cis junction.
    route("35.10", "C#C", "O=C1OC(=O)C2C=CC12", ("photochemical 2+2", "O=C1OC(=O)C=C1"))
    for product in ("O=C(O)/C=C/C=C\\C(=O)OCCCC", "O=C(O)/C=C\\C=C\\C(=O)OCCCC"):
        route("35.10", "O=C(O)[C@H]1C=C[C@H]1C(=O)OCCCC", product, "4pi ring opening")
    # Enol of oxidized A, with the cyclopropane bridge on one face.
    route("35.11", "O=CC1=C[C@]23C[C@]2(CCCC3(C)C)C=C1O",
          "O=CC1=C(O)C=C2CC(=C1)C(C)(C)CCC2", "6pi ring opening")
    # First Cope step; a direct suprafacial [1,3]-H shift cannot then
    # restore aromaticity. The acid-mediated path is outside this check.
    route("35.12", "Oc1cccc([C@H]2C[C@H]2C=C)c1", "OC1=CC=CC2=CCC=CCC12", "Cope rearrangement")
    check("35.12", "allowed", ("sigmatropic", 4, "thermal", 0), False)
    route("35.13", "O=C1CCCC(=O)C1", "O=C1CCCC(NCC#C)=C1", ("enamine formation", "NCC#C"))
    check("35.13", "tautomer inclusion", "O=C1CCCC(=N)C1C=C=C", "O=C1CCCC(N)=C1C=C=C")

    # Oxetane to orthoester, R taken as methyl. All three O atoms retained.
    check("36.1", "balanced", (["CC(=O)OCC1(C)COC1"], ["CC12OCC(C)(CO1)CO2"]), True)
    # Anti oxime geometry is tested explicitly, before Beckmann migration.
    oxime = "O/N=C1/C(c2ccc(C)cc2)CCCC1"
    route("36.2", "O=C1C(c2ccc(C)cc2)CCCC1", oxime, "oxime formation")
    # Supply the anti isomer independently of the preceding E/Z prediction.
    route("36.2", oxime, "O=C1NC(c2ccc(C)cc2)CCCC1", "Beckmann rearrangement")
    # One alkene only. The OH and adjacent methyl are trans after oxidation.
    route("36.3", r"C/C1=C/CC/C(C)=C\CC1", "C/C1=C/CC[C@H](C)[C@@H](O)CC1",
          "internal alkene hydroboration")
    route("36.4", "CC(C)(C)C(=C=O)C(C)(C)C", "CC(C)(C)C1(C(C)(C)C)OC1=O", "epoxidation")
    # Sites on the supplied bromohemiaminal for intramolecular displacement.
    hemiaminal = "CN1CCCC2(Br)CCCC(C)(C)C12O"
    check("36.5", "electrophile", hemiaminal, [5])
    check("36.5", "nucleophile", hemiaminal, [1, 14])
    # Drawn product: methyl away; CO2Et > CHO > Ph > Me. No inference
    # from rotation sign, nor a test of migration or of optical purity.
    check("36.6", "CIP", "C[C@@](C=O)(c1ccccc1)C(=O)OCC", [(1, "S")])
    route("36.7", "OC1(CCC1)C1(O)CCC1", "O=C1CCCC12CCC2", "pinacol rearrangement")
    route("36.7", "O=C1CCCC12CCC2", "OC1CCCC12CCC2", "carbonyl reduction")
    bv = "Baeyer-Villiger oxidation"
    route("36.8", "O=C1CC[C@H]2C(=O)C[C@H]2O1", "O=C1CC[C@H]2OC(=O)C[C@H]2O1", bv)
    # Score the manual's aryl migration, not a general aldehyde preference.
    route("36.8", "O=Cc1ccc(Cl)cc1", "O=COc1ccc(Cl)cc1", bv)
    route("36.8", "CC(C)C[C@H](C)C(=O)[C@@H](C)CC(C)C",
          "CC(C)C[C@H](C)C(=O)O[C@@H](C)CC(C)C", bv)
    # Model strong acid by pH 1, before ionization of the tertiary alcohol.
    check("36.9", "dominant", ("NCCC1(O)c2ccccc2CCC12CCCC2", 1),
          "[NH3+]CCC1(O)c2ccccc2CCC12CCCC2")
    check("36.10", "meso", "C[C@]1(O)CC[C@@]1(C)O", True)
    route("36.10", "C[C@]1(O)CC[C@@]1(C)O", "CC(=O)C1(C)CC1", "pinacol rearrangement")
    # Acid chloride is a possible intermediate, not the isolated product.
    route("36.11", "CC(C)(C)N1CC1C(=O)O", "CC(C)(C)N1CC1C(=O)Cl", "acid chloride formation")
    check("36.11", "balanced", (["CC(C)(C)N1CC1C(=O)O", "O=S(Cl)Cl"],
                                ["CC(C)(C)N1CC(Cl)C1=O", "O=S=O", "Cl"]), True)
    # Supply the cis-fused aldol from A; test the final dehydration.
    route("36.12", "C[C@]12CCCC[C@@]1(C)CC(=O)CC2O",
          "C[C@]12CCCC[C@@]1(C)CC(=O)C=C2", "aldol dehydration")
    # Second substrate, hydrolysis and acidic workup. Net loss of water
    # on fragmentation cancels its consumption in opening the lactone.
    check("36.13", "balanced", (["CC1(O)CCC2CCC(=O)OC2(C(=O)O)C1"],
                                ["CC(=O)CCC(C(=C)C(=O)O)CCC(=O)O"]), True)
    # Two different enols after cleavage, common diketone constitution.
    for enol in ("OC1=CC2CCCC2C(=O)CCC1", "OC1=C2CCCC2CC(=O)CCC1"):
        check("36.14", "tautomer inclusion", enol, "O=C1CC2CCCC2C(=O)CCC1")
    # Account for both tosylate and CO2. E,E geometry supplied, not scored.
    check("36.15", "balanced", (["C123OCC(C(=O)[O-])C(O1)CCC2(C)C(OS(=O)(=O)c1ccc(C)cc1)CCC3"],
                                ["O=C1OC/C=C/CC/C(C)=C/CCC1", "O=C=O", "Cc1ccc(S(=O)(=O)[O-])cc1"]), True)
    # Competing, symmetry-related carbonyls in the alkoxide.
    check("36.16", "electrophile", "[O-]Cc1ccccc1CC1(C)C(=O)CC(C)(C)CC1=O", [11, 18])
    route("36.17", "O=C1CCCC1", "C1=C(N2CCCC2)CCC1", ("enamine formation", "N1CCCC1"))
    # Net Michael skeleton after hydrolysis, before further condensation.
    route("36.17", "O=C1CCCC1", "O=C1CCCC1C1CCCC1C=O", ("Michael addition", "O=CC1=CCCC1"))
    route("36.18", "CCC(=O)C1CC1(C)OC(C)=O", "CCC(=O)C1CC1(C)O", "acetyl alcohol deprotection")
    # One representative cis epoxide; the manual does not select a face.
    route("36.19", "COC(=O)CCC1C(=O)C=CC1(C)C", "COC(=O)CCC1C(=O)[C@H]2O[C@H]2C1(C)C", "epoxidation")
    # Deprotonated tosylhydrazone to alkynyl aldehyde, N2 and sulfinate.
    check("36.19", "balanced", (["COC(=O)CCC1C(=N[N-]S(=O)(=O)c2ccc(C)cc2)C2OC2C1(C)C"],
                                ["COC(=O)CCC(C#C)C(C)(C)C=O", "N#N", "Cc1ccc(S(=O)[O-])cc1"]), True)
    # Rearranged bromohydrin, not direct capture; skeleton only.
    check("36.20", "connectivity", ("CC12OC1CC1CC2C1(C)C", "HBr", None), "CC12CC(CC1O)C(C)(C)C2Br")
