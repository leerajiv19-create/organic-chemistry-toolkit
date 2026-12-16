"""Selected manual probes, PDF pp. 335–376.

Structures and intermediates are supplied. A specified enantiomer can stand
for a relative configuration; inclusion does not measure facial preference.
Anti tests use one sampled minimum as a proxy for a large vicinal coupling
or a diaxial arrangement, not a computed J, NOE or conformer population.
"""


def cases(check):
    def route(ref, start, product, *steps):
        path = [(op, None) if isinstance(op, str) else op for op in steps]
        check(ref, "guided", (start, path), product)

    def anti(ref, structure, torsion, expected=True):
        check(ref, "anti", (structure, torsion), expected)

    # Count configurational pairs, not alternative chair drawings.
    for spiro in ("O1CCCCC12OCC(O)CC2", "O1CCCCC12OCCC(O)C2"):
        check("31.1", "enantiomer pairs", spiro, 2)

    # Neutral workup of the intramolecular bromoamination; topology only.
    check("31.2", "connectivity", ("C12C=CC(O2)CNCC1", "Br2", None),
          "C12C3C(Br)C(O2)CN3CC1")

    sugar = "C[C@H]1O[C@H](OC)C[C@H](O)[C@@H]1OC"
    # The two axial H are on the vicinal Me- and MeO-bearing carbons.
    anti("31.3", sugar, "[H][$([CH][CH3])][CH][H]")
    check("31.3", "nonexchangeable integrals", sugar, [1, 1, 1, 1, 1, 1, 3, 3, 3])

    # S338–339: the oxetane sketch appears to saturate the untouched
    # vinyl group. Check atom accounting with that double bond retained
    # and HI as coproduct; this cannot distinguish cyclization rates.
    for side, conserved in (("CC", False), ("C=C", True)):
        product = f"IC[C@H]1[C@H]({side})[C@@H](c2ccccc2)O1"
        check("31.4", "balanced", (["C=CC(C=C)C(O)c1ccccc1", "II"], [product, "I"]), conserved)
    # Supply the cyclic iminium. Check the terminal enol needed for
    # Mannich closure, not the relative populations of enols.
    check("31.5", "tautomer inclusion", "CC(=O)CC(C)(C)[N+]1=CCCC1",
          "C=C(O)CC(C)(C)[N+]1=CCCC1")
    route("31.6", "C=CC(O)CC1CCCN1", "C=CC(=O)CC1CCCN1", "allylic alcohol oxidation")

    enone = "CCC(=O)/C=C/CC(C)C"
    check("31.7", "carbon signals", enone, 8)
    check("31.7", "integrals", enone, [1, 1, 1, 2, 2, 3, 6])
    check("31.7", "C range", (enone, 2, 191.6), True)
    hindered = "CC(C)(C)C(=O)/C=C/C(C)(C)C"
    route("31.8", "CC(C)(C)C(C)=O", hindered,
          ("aldol addition", "CC(C)(C)C=O"), "aldol dehydration")
    check("31.8", "connectivity", (hindered, "HBr", None), "CC(C)(C)C(=O)CC(Br)C(C)(C)C")
    check("31.8", "integrals", "CC(C)(C)C(=O)C[C@H](Br)C(C)(C)C", [1, 1, 1, 9, 9])

    # Junction H–H torsion, with the N-adjacent H as the reporter.
    junction = "[H][CH;R2][CH;R2][H]"
    anti("31.9", "O=C1CC[C@H]2C(=O)CCC[C@@H]2N1", junction)
    anti("31.9", "O=C1CC[C@H]2C(=O)CCC[C@H]2N1", junction, False)
    # Symmetric and asymmetric dimethyl ketals: methyl equivalence.
    check("31.10", "integrals", "CC(C)(C)[C@H]1O[C@@H](C)C(=O)[C@@H](C)O1", [1, 2, 6, 9])
    check("31.10", "integrals", "CC(C)(C)C1O[C@@H](C)C(=O)[C@H](C)O1", [1, 1, 1, 3, 3, 9])

    # Include the tert-butyl singlet annotated in the answer diagram.
    fragment = "CC(C)(C)OC(=O)[C@H]1[C@H](C)[C@@H]1/C=C/C(=O)OCC"
    check("31.11", "integrals", fragment, [1, 1, 1, 1, 1, 2, 3, 3, 9])
    check("31.11", "splitting", (fragment, 11), "dd")
    for tag, large in (("@", True), ("@@", False)):
        tetralin = f"COc1cc2c(cc1)CC[C@H](C(=O)OC)[C{tag}H]2C#N"
        anti("31.12", tetralin, "[H][CH;R][CH;R][H]", large)
    muscarine = "C[C@H]1[C@H](O)C[C@@H](C[N+](C)(C)C)O1"
    check("31.13", "nonexchangeable integrals", muscarine, [1, 1, 1, 1, 1, 1, 1, 3, 9])
    # Supply the chlorohydrin after C–C addition, one trans-product path.
    epoxide = "c1ccccc1[C@H]1[C@H](c2ccc([N+](=O)[O-])cc2)O1"
    route("31.14", "c1ccccc1[C@H](O)[C@H](Cl)c1ccc([N+](=O)[O-])cc1",
          epoxide, "halohydrin closure")
    check("31.14", "nominal mass", epoxide, 241)
    check("31.14", "aromatic H", epoxide, 9)

    # Me for R on the amine; opening inverts the carbon opposite the ester.
    epoxy_ester = "COC(=O)[C@H]1CC[C@H]2[C@H](O2)C1"
    check("32.1", "candidate", ("COC(=O)[C@H]1CCC=CC1", "mCPBA", None), epoxy_ester)
    route("32.1", epoxy_ester, "COC(=O)[C@H]1CC[C@@H](NC)[C@H](O)C1",
          ("primary amine epoxide opening", "CN"))
    # S352 shows the epimerized ester even after LAH in the header.
    # Follow the explanation for the separate reduction to CH2OH.
    route("32.2", "C1CCC2=C(C(=O)OCC)CCN12", "C1CC[C@H]2[C@@H](C(=O)OCC)CCN12",
          "alkene hydrogenation")
    route("32.2", "C1CC[C@H]2[C@H](C(=O)OCC)CCN12", "C1CC[C@H]2[C@H](CO)CCN12",
          "LiAlH4 ester reduction")
    # R1 = Me, R2 = Et. Test directed reduction and retention at both
    # alcohol carbons during mesylation, not the subsequent N bridge.
    diol = "O[C@H]1[C@H](C)[C@@H](CC)[C@H](CO)C1"
    check("32.3", "candidate", ("O=C1[C@H](C)[C@@H](CC)[C@H](CO)C1", "NaBH4", None), diol)
    route("32.3", diol, "CS(=O)(=O)O[C@H]1[C@H](C)[C@@H](CC)[C@H](COS(C)(=O)=O)C1",
          "alcohol mesylation", "alcohol mesylation")
    check("32.4", "connectivity", ("O=C1C=CC(C)(CC(=O)OCC)CC1", "Grignard", "C[Mg]Br"),
          "CC1(O)C=CC(C)(CC(=O)OCC)CC1")
    # Supply rearranged hydroxy acid for the cis-fusion hypothesis.
    route("32.4", "CC1=C[C@H](O)[C@@](CC(=O)O)(C)CC1",
          "CC1=C[C@H]2[C@@](CC(=O)O2)(C)CC1", "gamma lactonization")
    # One ester hydrolysis; no assignment of the pseudoasymmetric site.
    route("32.5", "C1CC[C@H]2[C@@H](C1)C2(C(=O)OCC)C(=O)OCC",
          "C1CC[C@H]2[C@@H](C1)C2(C(=O)O)C(=O)OCC", "ester hydrolysis")
    # Spiro imide: oxidation erases the alcohol configuration.
    imide = "O=C1NC(=O)c2cnccc2[C@]12CC"
    route("32.6", imide + "[C@H](O)C2", imide + "[C@@H](O)C2",
          "secondary alcohol to ketone", "NaBH4 ketone reduction")
    tosylate = "Cc1ccc(S(=O)(=O)OC[C@@H]2CCC(=O)O2)cc1"
    route("32.7", "OC[C@@H]1CCC(=O)O1", tosylate, "alcohol tosylation")
    # Protonated form of the transient alkoxide before epoxide closure.
    route("32.7", tosylate, "Cc1ccc(S(=O)(=O)OC[C@@H](O)CCC(=O)OC)cc1",
          ("transesterification", "CO"))

    # Opposite epoxide faces direct CN to different positions. NaCN
    # profile tested on internal epoxides, followed by geometry checks
    # on supplied products independently of profile coverage.
    for tag, other, sites in (("@@", "@", "[C@@H](O)[C@@H]2C#N"), ("@", "@@", "[C@@H](C#N)[C@@H]2O")):
        core = "C[C@@]12CCCC[C@H]1CC"
        substrate = core + f"[C{tag}H]3[C{other}H]2O3"
        product = core + sites
        check("32.9", "candidate", (substrate, "NaCN", None), product)
        anti("32.9", product, "O[CH][CH][$(C#N)]")

    # Anomeric H vs a neighbouring methylene H: axial in the first
    # chair, equatorial in the second (axial anomeric OH).
    reporter = "[H][$([CH]([OH])O)][CH2][H]"
    anti("32.10", "O[C@H]1CC[C@H](OC)[C@@H](C)O1", reporter)
    anti("32.10", "C[C@H]1[C@H](O)[C@@H](OC)C[C@H](O)O1", reporter, False)
    bromoether = "CC1(C)O[C@@H](C)CC[C@@H]1Br"
    check("32.11", "connectivity", ("CC(C)=CCCC(O)C", "Br2", None), "CC1(C)OC(C)CCC1Br")
    anti("32.11", bromoether, "[H][$([CH]Br)][CH2][H]")
    anti("32.11", bromoether, "[H][$([CH]O)][CH2][H]")
    # Test migration during protection; supply the migrated ketal for
    # epoxidation, then the fluorohydrin after HF opening.
    protected = "C[C@@]12CCCC=C1CC3(OCCO3)CC2"
    route("32.12", "C[C@@]12CCCCC1=CC(=O)CC2", protected, "cyclic ketal protection")
    check("32.12", "candidate", (protected, "mCPBA", None),
          "C[C@@]12CCC[C@H]3[C@@]1(O3)CC4(OCCO4)CC2")
    route("32.12", "C[C@@]12CCC[C@@H](F)[C@@]1(O)CC3(OCCO3)CC2",
          "C[C@@]12CCC[C@@H](F)C1=CC(=O)CC2", "cyclic ketal deprotection", "aldol dehydration")

    # R = Me. Generic carbonyl reduction is only a topology/stereo
    # proxy for zinc chelation; ozonolysis starts from the drawn alcohol.
    ester = "[C@H](C(=O)OCc1ccccc1)CC"
    allylic = "C=C(C)[C@H](O)" + ester
    ketone = "CC(=O)[C@H](O)" + ester
    route("33.2", "C=C(C)C(=O)" + ester, allylic, "carbonyl reduction")
    route("33.2", allylic, ketone, "reductive ozonolysis")
    route("33.2", ketone, "C[C@H](O)[C@H](O)" + ester, "carbonyl reduction")
    # Check the remote stereocentres and disappearance of the unresolved
    # sulfone-bearing centre on supplied structures. No C–C coupling model.
    check("33.3", "CIP", "CC[C@@H](C)C(S(=O)(=O)c1ccccc1)CC[C@@H](C)CCOCc1ccccc1",
          [(2, "R"), (4, "?"), (16, "R")])
    check("33.3", "CIP", "CC[C@@H](C)CCC[C@@H](C)CCOCc1ccccc1", [(2, "R"), (7, "R")])
    route("33.4", "C[C@H](O)CC(=O)OCC", "C[C@H](O)[C@H](C(=O)OCC)CC=C",
          ("enolate alkylation", "C=CCBr"))
    # R = methyl; neutral ketone stands in for the selected enolate.
    silyl = "C[Si](C)(C)O[C@@H](C(C)(C)C)C(=O)"
    route("33.5", silyl + "CC", silyl + "[C@@H](C)[C@H](O)C", ("aldol addition", "CC=O"))
    # S369 methoxide opening gives the methyl ester. Supply its neutral
    # iodohydrin, then hydrolyze to reconcile the acid in the question.
    route("33.6", "IC[C@@H](O)[C@@H](C)CC(=O)OC", "C1[C@@H](O1)[C@@H](C)CC(=O)O",
          "halohydrin closure", "ester hydrolysis")
    chlorohydrin = "CCCC[C@H](O)[C@@H](Cl)CC"
    check("33.8", "candidate", ("CCCCC(=O)[C@@H](Cl)CC", "NaBH4", None), chlorohydrin)
    route("33.8", chlorohydrin, "CCCC[C@H]1[C@@H](CC)O1", "halohydrin closure")
    # Net methanolysis via the hydroxy acid; C8 configuration unspecified.
    # Read the unlabelled C6 wedge as H to agree with the numbered open chain.
    acetonide = "CC1(C)OCC(O1)C(C)(C)"
    route("33.9", acetonide + "[C@@H]1CC[C@@H](C)CC(=O)O1",
          acetonide + "[C@@H](O)CC[C@@H](C)CC(=O)OC", "lactone hydrolysis", "methyl ester formation")
    azide = "CC[C@H](O)[C@H](N=[N+]=[N-])CC"
    route("33.10", "CC/C=C/CC", azide, "epoxidation", "azide epoxide opening")
    route("33.10", azide, "CC[C@H](O)[C@H](N)CC", "azide reduction")
    # Aldehyde is S. Test the drawn syn adduct, not the reported ratio.
    route("33.11", "CCC(=O)C(C)(C)O[Si](C)(C)C",
          "C1CCCCC1[C@H](C)[C@H](O)[C@@H](C)C(=O)C(C)(C)O[Si](C)(C)C",
          ("aldol addition", "C1CCCCC1[C@H](C)C=O"))
    dibenzyl = "c1ccccc1C[C@H](N(Cc2ccccc2)Cc2ccccc2)"
    route("33.12", dibenzyl + "C=O", dibenzyl + "[C@H](O)C#N", "cyanohydrin formation")
    route("33.12", dibenzyl + "[C@H](O)C#N", dibenzyl + "[C@H](O)C(=O)O", "nitrile hydrolysis")
    boc = "c1ccccc1C[C@H](NC(=O)OC(C)(C)C)"
    route("33.12", boc + "C=O", boc + "[C@@H](O)C=C", ("Grignard addition", "C=C[Mg]Br"))
    route("33.12", boc + "[C@@H](O)C=C", boc + "[C@@H](O)C=O", "reductive ozonolysis")
