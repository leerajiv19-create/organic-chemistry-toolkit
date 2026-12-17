"""Offline adaptations of additional checked exam subparts."""


def _exam_questions():
    from ._practice_reactions import _Question

    return (
        _Question("Exam · Fall 2015 2-2a", "Where does methanol add, and on which face relative to Br?",
                  "CC/C(C)=C/CC", "Br2", ("CC[C@](C)(OC)[C@H](Br)CC", "CC[C@@](C)(OC)[C@@H](Br)CC"),
                  "Methanol opens the bromonium ion at the more substituted carbon from behind. "
                  "The two faces of the alkene give mirror images.",
                  solvent="MeOH", major=True),
        _Question("Exam · Fall 2015 2-2b", "Draw the dibromides with both ring faces considered.",
                  "CC1CC=CC1", "Br2", ("C[C@H]1C[C@@H](Br)[C@H](Br)C1", "C[C@@H]1C[C@H](Br)[C@@H](Br)C1"),
                  "Bromide opens the bromonium ion from the opposite face. The two Br atoms are trans "
                  "in both members of the mirror pair.",
                  solvent="CH2Cl2", major=True),
        _Question("Exam · Fall 2015 2-2d", "How are the two methyl groups on the alkene related after reduction?",
                  "C[C@H]1CC(C)=C(C)C[C@@H]1C", "H2/Pd-C", ("C[C@H]1C[C@@H](C)[C@@H](C)C[C@@H]1C",),
                  "Both hydrogens arrive on one face, leaving the two alkene methyls cis. "
                  "The original pair stays trans.", major=True),
        _Question("Exam · Fall 2015 2-2e", "Which stereoisomers can form in the peroxide reaction?",
                  "CC1=CCCCC1", "HBr/ROOR",
                  ("C[C@H]1[C@@H](Br)CCCC1", "C[C@@H]1[C@H](Br)CCCC1",
                   "C[C@H]1[C@H](Br)CCCC1", "C[C@@H]1[C@@H](Br)CCCC1"),
                  "Br adds to leave the more substituted radical. Hydrogen transfer can give cis or trans "
                  "products, each as a mirror pair.", major=True),
        _Question("Exam · Fall 2015 2-4b", "Does Br end up on the ring or on its side chain?",
                  "C[C@H]1CC(=C)C[C@H](C)C1", "HBr/ROOR", ("C[C@H]1C[C@@H](CBr)C[C@H](C)C1",),
                  "Attack by a bromine radical at the outer carbon leaves a tertiary ring radical. "
                  "Hydrogen transfer gives a bromomethyl group.", major=True),
        _Question("Exam · Fall 2015 2-5a", "Where can a hydride shift place the chloride?",
                  "C=CC1CCCCC1", "HCl", ("CCC1(Cl)CCCCC1",),
                  "Hydride moves from the ring to the adjacent carbocation. Chloride traps the resulting "
                  "tertiary ring cation on the carbon bearing ethyl.",
                  solvent="CH2Cl2", major=True),
        _Question("Exam · Fall 2015 3-2c", "Which bond becomes double when the junction hydrogen is removed?",
                  "C[C@@H]1CCC[C@H]2CCCC[C@]12Br", "NaOMe", ("C[C@@H]1CCCC2CCCCC1=2",),
                  "Loss of the junction H and Br makes the shared ring edge a double bond. "
                  "The methyl-bearing center retains its configuration.",
                  solvent="MeOH", major=True),
        _Question("Exam · Fall 2015 3-2d", "Where can elimination place the double bond on this side chain?",
                  "BrCCC1CCCCC1", "KOtBu", ("C=CC1CCCCC1",),
                  "Only the adjacent methylene supplies a beta hydrogen. Removing it as Br leaves "
                  "creates a terminal alkene.", solvent="tBuOH", major=True),
        _Question("Exam · Fall 2015 3-2e", "What replaces the aryl bromine after the water workup?",
                  "Cc1ccc(Br)cc1", "Mg then water", ("Cc1ccccc1",),
                  "Magnesium inserts into the carbon–bromine bond. Water protonates the aryl carbon "
                  "of the Grignard reagent to give toluene.", solvent="ether", major=True),
        _Question("Exam · Fall 2015 3-5a", "Draw the organic ion just after substitution, before proton loss.",
                  "CC[C@H](Br)C", "dimethylamine", ("CC[C@@H]([NH+](C)C)C",),
                  "Backside attack inverts the carbon bearing Br. Nitrogen still bears H and now has "
                  "four bonds, so it carries a positive charge.", major=True),
        _Question("Exam · Fall 2016 1a", "Do Br and methyl end up on the same ring carbon?",
                  "CC1=CCCCC1", "HBr", ("CC1(Br)CCCCC1",),
                  "Adding H to the less substituted carbon puts the positive charge on the carbon "
                  "bearing methyl. Bromide attacks there.", major=True),
        _Question("Exam · Fall 2016 1c", "Does reduction create a stereocenter at the methyl-bearing carbon?",
                  "CC1=CCCCC1", "H2/Pd-C", ("CC1CCCCC1",),
                  "Hydrogenation gives methylcyclohexane. The two paths around the saturated ring "
                  "are identical, so no stereocenter remains.", major=True),
        _Question("Exam · Fall 2016 2c", "How many stereoisomers result from syn hydrogenation of this E alkene?",
                  "CC/C(C)=C(C)/CC", "H2/Pt-C", ("CC[C@H](C)[C@@H](C)CC", "CC[C@@H](C)[C@H](C)CC"),
                  "Both H atoms add on the same face. With the ethyl groups initially opposite, "
                  "the two faces give an enantiomeric pair.", major=True),
        _Question("Exam · Fall 2016 2d", "Draw the anti addition products while tracking the original bromine.",
                  "Br[C@H]1C=CCC1", "Br2", ("Br[C@H]1[C@@H](Br)[C@H](Br)CC1", "Br[C@H]1[C@H](Br)[C@@H](Br)CC1"),
                  "The existing Br stays in place. The new bromines are trans to each other, "
                  "giving two diastereomers relative to the first Br.", major=True),
        _Question("Exam · Fall 2016 3b", "How does ring closure affect the carbon bearing Br?",
                  "SCC[C@@H]1[C@H](Br)CCCC1", "NaOEt", ("C1CCC[C@@H]2CCS[C@@H]12",),
                  "Ethoxide removes the thiol proton. The thiolate displaces Br from behind, "
                  "inverting that carbon and closing a trans-fused five-membered ring.",
                  solvent="EtOH", major=True),
        _Question("Exam · Fall 2016 3c", "On which face does the new methylene bridge form?",
                  "C1CCC[C@@H]2CCC=C[C@@]12C", "ICH2ZnI/ether", ("C1CCC[C@@H]2CC[C@H]3C[C@H]3[C@@]12C",),
                  "The junction methyl shields one face. Methylene transfer makes both new bonds "
                  "on the opposite face.", solvent="ether", major=True),
        _Question("Exam · Fall 2016 3d", "Which neighboring carbon has a hydrogen anti to axial Br?",
                  "Br[C@H]1[C@H](C)CCCC1", "NaOtBu", ("C1=C[C@H](C)CCC1",),
                  "In the chair with axial Br, methyl occupies one adjacent axial position. "
                  "Only the other neighbor supplies the trans-diaxial hydrogen.",
                  solvent="tBuOH", major=True),
        _Question("Exam · Fall 2016 3e", "Which double bond can this small cage accommodate after elimination?",
                  "Br[C@H]1C[C@H]2CC[C@@H]1C2", "NaOtBu", ("C1=C[C@H]2CC[C@@H]1C2",),
                  "A bridgehead double bond would force poor orbital alignment. Elimination toward "
                  "the adjacent methylene would give norbornene. The cage lacks an anti hydrogen; "
                  "this is a conditional product, not a prediction of ordinary anti E2.", solvent="tBuOH", major=True),
        _Question("Exam · CHEM 3371 9a", "Where does benzene attach to the protonated alkene?",
                  "CC1=CCCC1", "H2SO4/benzene", ("CC1(c2ccccc2)CCCC1",),
                  "Benzene attacks the tertiary carbocation at the methyl-bearing ring carbon. "
                  "Loss of a proton restores aromaticity.", partner="c1ccccc1", major=True),
        _Question("Exam · CHEM 3371 9b", "Which carbonyl compound forms after hydration and tautomerization?",
                  "CCC#CCC", "Hg(OAc)2/H2O", ("CCC(=O)CCC",),
                  "The two ends of the triple bond are equivalent. Either orientation gives an enol "
                  "that tautomerizes to hexan-3-one.", solvent="water", major=True),
        _Question("Exam · CHEM 3371 9c", "Which allylic chlorides follow from kinetic 1,2 addition?",
                  "CC1=CCCC=C1", "HCl (kinetic)", ("C[C@]1(Cl)C=CCCC1", "C[C@@]1(Cl)C=CCCC1"),
                  "Protonation gives an allylic cation with a tertiary resonance contributor. "
                  "Chloride can capture that methyl-bearing carbon from either face.", major=True),
        _Question("Exam · CHEM 3371 10b", "What ring forms when the acetal is hydrolyzed and the amine reacts?",
                  "COC(OC)CCc1ccccc1N", "H3O+ then TsOH", ("c1ccc2c(c1)CCC=N2",),
                  "Hydrolysis reveals an aldehyde. The nearby amine attacks it, closing a six-membered "
                  "ring that loses water to give an imine.", solvent="benzene", major=True),
        _Question("Exam · CHEM 3371 10c", "Which aromatic substituent does propylamine replace?",
                  "O=[N+]([O-])c1ccc(F)cc1", "alkylamine/SNAr", ("CCCNc1ccc([N+](=O)[O-])cc1",),
                  "Nitrogen attacks the carbon bearing F. The para nitro group stabilizes the anionic "
                  "intermediate, and fluoride departure restores aromaticity.", partner="CCCN", major=True),
        _Question("Exam · CHEM 3371 11b", "What is the relative orientation of the methyl groups after dehydration?",
                  "O=C(O)[C@@H](C)[C@@H](C)C(=O)O", "P2O5", ("O=C1[C@@H](C)[C@@H](C)C(=O)O1",),
                  "Closing the diacid to a five-membered anhydride preserves both stereocenters. "
                  "The methyl groups lie on the same face.", major=True),
        _Question("Exam · CHEM 3371 11c", "Which atom bonds to the incoming methyl group?",
                  "CC1(CCCC1)C(=O)O", "CH3I/K2CO3", ("CC1(CCCC1)C(=O)OC",),
                  "Carbonate converts the acid to a carboxylate. Oxygen attacks methyl iodide "
                  "and displaces iodide to form the methyl ester.", major=True),
        _Question("Exam · Spring 2018 13a", "Which alkene carbon becomes bonded to chlorine?",
                  "CC=C(C)C", "HCl", ("CCC(C)(C)Cl",),
                  "Protonation at the carbon bearing H gives a tertiary carbocation. Chloride attacks "
                  "the carbon bearing two methyl groups.", solvent="CHCl3", major=True),
        _Question("Exam · Spring 2018 13c", "Draw both alcohols after hydroboration and oxidative workup.",
                  "C=C(C)[C@H](C)c1ccccc1", "BH3", ("OC[C@H](C)[C@H](C)c1ccccc1", "OC[C@@H](C)[C@H](C)c1ccccc1"),
                  "Boron adds at the terminal carbon and is replaced by OH. The original stereocenter "
                  "stays fixed, so the two faces give diastereomers.", solvent="THF", major=True),
        _Question("Exam · Spring 2018 13d", "How does a hydride shift change the position of Br?",
                  "C=CC(C)C", "HBr", ("CCC(C)(C)Br",),
                  "Hydride migration converts the secondary carbocation into a tertiary one. "
                  "Bromide then attacks the carbon bearing two methyl groups.", solvent="CHCl3", major=True),
        _Question("Exam · Spring 2018 13e", "What relative stereochemistry do the two bromines acquire?",
                  "CC1=CCCC1", "Br2", ("C[C@@]1(Br)CCC[C@H]1Br", "C[C@]1(Br)CCC[C@@H]1Br"),
                  "Backside opening of the bromonium ion puts the bromines on opposite ring faces. "
                  "The two approaches give mirror images.", solvent="CHCl3", major=True),
        _Question("Exam · Spring 2018 14a", "How does ethylene glycol protect the ketone?",
                  "O=C1CC(Br)CCC1", "ethylene glycol/H+", ("BrC1CCCC2(OCCO2)C1",),
                  "Both glycol oxygens bond to the former carbonyl carbon, giving a five-membered "
                  "ketal ring. The starting C–Br stereochemistry is unspecified.", major=True),
        _Question("Exam · Spring 2018 14c", "Where is the new double bond, and which geometries are possible?",
                  "CCCC=O", "secondary amine/H+", ("CC/C=C/N(C)C", r"CC/C=C\N(C)C"),
                  "The iminium ion loses a proton from the adjacent carbon, forming an enamine. "
                  "The new carbon–carbon double bond can be E or Z.", partner="CNC", major=True),
        _Question("Exam · Spring 2018 14e", "Which stereocenter can vary when this hydroxy aldehyde cyclizes?",
                  "C[C@@H](O)CCCC=O", "TsOH (cat)", ("C[C@@H]1CCC[C@H](O)O1", "C[C@@H]1CCC[C@@H](O)O1"),
                  "The alcohol attacks either face of the aldehyde to close a six-membered hemiacetal. "
                  "Only the former carbonyl carbon gains a new configuration.", major=True),
    )
