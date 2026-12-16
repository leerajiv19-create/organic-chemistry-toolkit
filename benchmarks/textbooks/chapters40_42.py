"""Selected solution-diagram probes, PDF pp. 477–519.

Guided steps supply the operation and partners. Exact inclusion does not
establish facial preference, ee, product ratios or a mechanism. Balances
test only the net bookkeeping of supplied structures, not product discovery.
"""


def cases(check):
    def route(ref, start, product, *steps):
        ops = [(op, None) if isinstance(op, str) else op for op in steps]
        check(ref, "guided", (start, ops), product)

    # Allylic bromide stands in for the activated acetate. Then test the
    # bromination/hydrolysis balance, including the departing ethoxy group.
    ether = "CCOC(=C)CC1(C)C(=O)CCC1=O"
    route("40.1", "CC1C(=O)CCC1=O", ether, ("enolate alkylation", "CCOC(=C)CBr"))
    check("40.1", "balanced", ([ether, "O=C1CCC(=O)N1Br", "O"],
                               ["BrCC(=O)CC1(C)C(=O)CCC1=O", "O=C1CCC(=O)N1", "CCO"]), True)
    # Formate as reductant: saturated norbornyl product, no exo/endo test.
    check("40.2", "balanced", (["C1=CC2CCC1C2", "Ic1ccccc1", "O=CO"],
                               ["c1ccccc1C1CC2CCC1C2", "O=C=O", "I"]), True)
    # Supplied cis fusion; test net carbamate removal with the alkene intact.
    route("40.3", "C1=C[C@@H]2N(C(=O)OCc3ccccc3)CC[C@@H]2CC1",
          "C1=C[C@@H]2NCC[C@@H]2CC1", "Cbz amine deprotection")
    # Hydroxy acid as a proxy for the carbonyl insertion intermediate.
    check("40.4", "balanced", (["OCc1ccccc1Br", "[C-]#[O+]"], ["O=C1OCc2ccccc21", "Br"]), True)
    route("40.4", "OCc1ccccc1C(=O)O", "O=C1OCc2ccccc21", "gamma lactonization")
    # The depicted syn isomer is chiral; removing both specifications
    # admits two pairs, not a prediction of which pair the catalyst gives.
    check("40.5", "meso", "O=C(O)[C@H]1C[C@@H](C(C(=O)OC)C(=O)OC)C=CC1", False)
    check("40.5", "enantiomer pairs", "O=C(O)C1CC(C(C(=O)OC)C(=O)OC)C=CC1", 2)
    # R = Me. Supply the allylic regioisomer for formal gamma transfer;
    # test the final double condensation independently of Wacker oxidation.
    route("40.6", r"O=C1/C(=C\O[Si](C)(C)C)CCCC1",
          r"C=CC(C)C1(O)/C(=C\O[Si](C)(C)C)CCCC1", ("Grignard addition", "C=CC(C)[Mg]Br"))
    check("40.6", "balanced", (["CC(=O)C(C)C1=C(C=O)CCCC1", "N"],
                               ["Cc1ncc2c(c1C)CCCC2", "O", "O"]), True)
    # Acyl rather than aryl Stille challenge. Use the registry's SnMe3
    # convention for the spectator alkyl groups; retain Z and E respectively.
    route("40.7", "O=C(Cl)c1ccccc1", "C/C=C(C)\\C(=O)c1ccccc1",
          ("Stille coupling", "C/C=C(C)\\[Sn](C)(C)C"))
    silyl = "CC(O[Si](c1ccccc1)(c1ccccc1)C(C)(C)C)CCC(=O)"
    route("40.7", silyl + "Cl", silyl + "/C=C/C(=O)OCc1ccccc1",
          ("Stille coupling", "C[Sn](C)(C)/C=C/C(=O)OCc1ccccc1"))
    # Preselect the less hindered allylic terminus and E geometry; test
    # N-alkylation with an allylic bromide surrogate, not Pd regioselection.
    route("40.8", "CNCc1cccc2ccccc12", "CN(Cc1cccc2ccccc12)C/C=C/C#CC(C)(C)C",
          ("amine alkylation", "BrC/C=C/C#CC(C)(C)C"))
    # Net annulation with HI loss. Balance cannot distinguish regioisomers.
    chain = "CCCN1CCN(c2ccccc2OC)CC1"
    indole = "CNS(=O)(=O)Cc1ccc2[nH]c([Si](CC)(CC)CC)c(" + chain + ")c2c1"
    check("40.10", "balanced", (["CNS(=O)(=O)Cc1ccc(N)c(I)c1", "CC[Si](CC)(CC)C#C" + chain],
                                [indole, "I"]), True)

    # R = Me. Carbonyl and R are opposite in the drawing (Z by N priority).
    route("41.1", "O=C(O)[C@@H]1CCCN1", "COC(=O)[C@@H]1CCCN1", "methyl ester formation")
    route("41.1", "COC(=O)[C@@H]1CCCN1C(=O)C(=O)CC", "NC(=O)[C@@H]1CCCN1C(=O)C(=O)CC",
          "ester ammonolysis")
    cyclic = "O=C1[C@@H]2CCCN2C(=O)[C@H](CC)N1"
    route("41.1", "O=C1[C@@H]2CCCN2C(=O)/C(=C/C)N1", cyclic, "alkene hydrogenation")
    route("41.1", cyclic, "N[C@@H](CC)C(=O)O", "lactam hydrolysis", "amide hydrolysis")
    # Resolution timing: test the chelated enol, the stereoisomer count
    # before dehydration and the amine handle for salt formation afterward.
    check("41.2", "tautomer inclusion", "O=C1CCCCC1C(=O)c1ccccc1", "O=C1CCCC/C1=C(/O)c1ccccc1")
    check("41.2", "isomer count", "OCCCNC1CCCCC1C(O)c1ccccc1", 8)
    check("41.2", "base sites", "OCCCNC1CCCC/C1=C\\c1ccccc1", [4])

    auxiliary = "N1[C@@H](C(C)C)COC1=O"
    route("41.3", "C=CC=C", "O=C(" + auxiliary + ")[C@@H]1CCC=CC1",
          ("Diels-Alder", "C=CC(=O)" + auxiliary))
    route("41.3", "CC/C=C/CO", "CC[C@@H]1[C@@H](CO)O1", "epoxidation")
    # The two dashed groups in the target imply retention at the attacked
    # carbon if read against this epoxide. Test the drawn target literally.
    # Inversion would give CC[C@@H](O)[C@@H](C)CO. Our methylcuprate
    # template rejects free OH; the source uses a different reagent (Me3Al).
    route("41.3", "CC[C@@H]1[C@@H](CO)O1", "CC[C@@H](O)[C@H](C)CO", "epoxide methyl opening")
    for alkene, diol in [
        ("CC(C)CC/C=C/CC", "CC(C)CC[C@@H](O)[C@H](O)CC"),
        ("CC(C)CC/C=C\\CC", "CC(C)CC[C@@H](O)[C@@H](O)CC"),
    ]:
        check("41.3", "candidate", (alkene, "OsO4", None), diol)
    # Supplied cis acetal; opposite-face propylation and net hydrolysis.
    alkylated = "O=C1[C@@](c2ccccc2)(CCC)O[C@H](C(C)(C)C)O1"
    route("41.4", "O=C1[C@H](c2ccccc2)O[C@H](C(C)(C)C)O1", alkylated,
          ("enolate alkylation", "CCCBr"))
    check("41.4", "balanced", ([alkylated, "O"], ["O=C(O)[C@](c1ccccc1)(O)CCC", "CC(C)(C)C=O"]), True)
    # R = Me. Hydrolyse the nitrile before removing the benzylic auxiliary.
    route("41.5", "CC=O", "CC=N[C@@H](C)c1ccccc1", ("imine formation", "N[C@@H](C)c1ccccc1"))
    route("41.5", "C[C@@H](C#N)N[C@@H](C)c1ccccc1", "C[C@@H](C(=O)O)N[C@@H](C)c1ccccc1",
          "nitrile hydrolysis")
    check("41.5", "CIP", "C[C@@H](C(=O)O)N", [(1, "S")])
    # Formal Ph2Cu- for PhMgBr/CuBr. Leave the new centre open before
    # equilibration; supply the major epimer for the reduction.
    route("41.6", "C[C@H]1CC(=O)C(=C(C)C)CC1", "C[C@H]1CC(=O)C(C(C)(C)c2ccccc2)CC1",
          ("Gilman conjugate addition", "c1ccccc1[Cu-]c1ccccc1"))
    ketone = "C[C@H]1CC(=O)[C@H](C(C)(C)c2ccccc2)CC1"
    menthol = "C[C@H]1C[C@@H](O)[C@H](C(C)(C)c2ccccc2)CC1"
    check("41.6", "chair", menthol, ["equatorial"] * 3)
    route("41.6", ketone, menthol, "carbonyl reduction")
    route("41.6", "C[C@H]1C[C@@H](OC(=O)CCl)[C@H](C(C)(C)c2ccccc2)CC1", menthol, "ester hydrolysis")
    # Net CBS reduction; in the second route oxidation precedes olefination.
    route("41.7", "O=C1C(CC(OC)OC)=CCC1", "O[C@H]1C(CC(OC)OC)=CCC1", "carbonyl reduction")
    epoxy = "CC[C@@H]1O[C@@]1(C)"
    route("41.7", "CC/C=C(\\C)CO", epoxy + "CO", "epoxidation")
    route("41.7", epoxy + "CO", epoxy + "/C=C/C(C)=O", "primary alcohol to aldehyde",
          ("Wittig reaction", "CC(=O)[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"))
    route("41.7", epoxy + "/C=C/C(C)=O", "CC[C@@H](O)[C@](O)(C)/C=C/C(C)=O", "epoxide hydrolysis")
    # Test the retained configuration on the supplied chiral-pool structures.
    for group in ("N", "O"):
        check("41.8", "CIP", "O=C(O)[C@@H](" + group + ")CC1CCCCC1", [(3, "S")])
    check("41.8", "balanced", (["O=C(O)[C@@H](N)CC1CCCCC1", "ON=O"],
                               ["O=C(O)[C@@H](O)CC1CCCCC1", "N#N", "O"]), True)
    # Ar = Ph. Follow the sulfide target rather than the repeated OTs label.
    route("41.9", "C[C@H](O)CC(=O)OC", "C[C@@H](Sc1ccccc1)CC(=O)OC",
          "alcohol tosylation", "sulfonate to phenyl sulfide")
    route("41.9", "OC[C@@H]1[C@@H](CC(OC)OC)O1", "OC[C@@H](O)[C@@H](N=[N+]=[N-])CC(OC)OC",
          "azide epoxide opening")
    check("41.9", "candidate", ("COC(=O)/C(C(C)C)=C/C", "OsO4", None),
          "COC(=O)[C@@](O)(C(C)C)[C@@H](O)C")
    for diol in ("CC[C@@H](O)[C@H](O)C", "CC[C@H](O)[C@@H](O)C"):
        check("41.10", "candidate", ("CC/C=C/C", "OsO4", None), diol)
    # Supply both chiral fragments. Net amidations omit protection chemistry.
    acid = "CCCC[C@H](C)C(=O)O"
    route("41.11", "CCC/C=C(\\C)C(=O)O", acid, "alkene hydrogenation")
    route("41.11", acid, "CCCC[C@H](C)C(=O)N[C@@H](CCC(=O)O)C(=O)Nc1cnc(C#N)cc1",
          ("amide formation", "N[C@@H](CCC(=O)O)C(=O)O"), ("amide formation", "Nc1cnc(C#N)cc1"))
    route("41.12", "c1cc2c(cc1/C=C(\\C)C(=O)O)OCO2", "c1cc2c(cc1C[C@@H](C)C(=O)O)OCO2",
          "alkene hydrogenation")
    route("41.12", "CC(C)c1cccc(/C(C)=C\\CO)c1", "CC(C)c1cccc([C@@H](C)CC=O)c1",
          "alkene hydrogenation", "primary alcohol to aldehyde")

    # Follow the wedges rather than the cysteine caption: sulfur raises
    # the priority of CH2S above CO2H. Both centres in L-cystine are R.
    cystine = "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O"
    check("42.2", "CIP", cystine, [(1, "R"), (6, "R")])
    check("42.2", "meso", cystine, False)
    route("42.2", "CC(=O)N[C@@H](CSSC[C@H](NC(C)=O)C(=O)O)C(=O)O", cystine,
          "amide hydrolysis", "amide hydrolysis")
    # Model peptide caps above; here supply the enzyme-selected L substrate.
    route("42.3", "CC(=O)N[C@@H](C)C(=O)O", "N[C@@H](C)C(=O)O", "amide hydrolysis")
    check("42.3", "tautomer inclusion", "CC1N=C(C)OC1=O", "Cc1nc(C)oc1O")
    # Use the benzoate specified in the explanation, not the inconsistent
    # BnO label after zinc. Net ester cleavage, not a zinc mechanism test.
    base = "n2cc(C)c(=O)[nH]c2=O"
    sugar = "C[C@H]1O[C@@H](" + base + ")C=C1"
    route("42.4", "O=C(c1ccccc1)O" + sugar, "O" + sugar, "ester hydrolysis")
    ribose = "OC[C@H]1O[C@@H](" + base + ")[C@H](O)[C@@H]1O"
    ms = "OS(C)(=O)=O"
    route("42.4", ribose, "CS(=O)(=O)OC[C@H]1O[C@@H](" + base + ")[C@H](" + ms + ")[C@@H]1" + ms,
          *["alcohol mesylation"] * 3)
    # Carbon-centred limiting form of the oxocarbenium. Locate the
    # electrophile without presupposing which face phenol attacks.
    check("42.5", "electrophile", "OC[C@H]1O[CH+][C@H](O)[C@@H](O)[C@@H]1O", [4])
    # Tripalmitin as the representative triester. Neutral hydrolysis convention
    # for the replay; test the fatty-acid ionization separately at high pH.
    acyl = "C" * 16 + "(=O)"
    fat = acyl + "OCC(OC(=O)" + "C" * 15 + ")COC(=O)" + "C" * 15
    route("42.6", fat, "OCC(O)CO", *["ester hydrolysis"] * 3)
    check("42.6", "dominant", (acyl + "O", 13), acyl + "[O-]")
    # Preserve the drawn side-chain and ring wedges. Leave new keto-form
    # stereocentres unspecified, as in the tautomer series.
    prefix = "OC[C@H](O)[C@H]1O"
    for form in ("C(=O)C(=O)C1O", "C(=O)C(O)C1=O", "C(O)=C(O)C1=O"):
        check("42.7", "retained tautomer", prefix + "C(=O)C(O)=C1O", prefix + form)
    # Pyridinium aldehyde shorthand. Supply the post-addition imine; no
    # direct displacement assumption or claim of enzymatic selectivity.
    route("42.8", "O=Cc1cc[nH+]cc1", "O=C(O)[C@H](CS)N=Cc1cc[nH+]cc1",
          ("imine formation", "N[C@@H](CS)C(=O)O"))
    route("42.8", "O=C(O)[C@H](CC#N)N=Cc1cc[nH+]cc1", "N[C@@H](CC#N)C(=O)O", "imine hydrolysis")
    check("42.8", "CIP", "N[C@@H](CC#N)C(=O)O", [(1, "S")])
    # Structural classification clues only: basic ring nitrogen vs indole NH.
    check("42.9", "base sites", "CC(=O)CC1CCCCN1", [9])
    check("42.9", "base sites", "NCCc1c[nH]c2ccc(O)cc12", [0])
    route("42.10", "CC(=O)C(C(=O)O)C1CCCCN1", "CC(=O)CC1CCCCN1", "beta-keto acid decarboxylation")
    # Net aldol dehydration from the linear tetraketide, then aromatization.
    dione = "CC1=CC(=O)CC(=O)C1C(=O)O"
    check("42.11", "balanced", (["CC(=O)CC(=O)CC(=O)CC(=O)O"], [dione, "O"]), True)
    check("42.11", "tautomer inclusion", dione, "Cc1cc(O)cc(O)c1C(=O)O")
    # Methanolysis of the supplied pyridinium ester after hydride transfer.
    route("42.12", "O=C(OCc1ccc[n+](Cc2ccccc2)c1)[C@@H](O)c1ccccc1",
          "COC(=O)[C@@H](O)c1ccccc1", ("transesterification", "CO"))
    # Carbon inventory and unsaturation of the two proposed skeletons.
    # Omit stereochemistry here; formula does not test cyclization order.
    for terpene in ("CC1=CCCC(C)=CCC(C)(C)C=CC1", "C=C1CCC=C(C)CCC2C1CC2(C)C"):
        check("42.13", "formula", terpene, "C15H24")
    # Formal leaving-group proxy at the common cation: test each beta site,
    # ignoring E/Z. No prediction of biosynthetic control or product ratios.
    # The first alkene is inferred from the beta sites on p. 519; the
    # product row repeats the exomethylene structure instead.
    for product in ("CC(C)=CCC=C(C)CCOC(C)=O", "CC(C)=CCCC(=C)CCOC(C)=O", "CC(C)=CCCC(C)=CCOC(C)=O"):
        check("42.14", "connectivity", ("CC(C)=CCCC(Br)(C)CCOC(C)=O", "EtOH", None), product)
