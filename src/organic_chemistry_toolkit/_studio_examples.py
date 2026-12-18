"""Editable starting projects. Only clues, never precomputed answers."""

from ._scheme_graph import _example, _linear_example


def _course_projects():
    """Original synthesis exercises keyed by the course tabs' topic order."""
    from ._course_examples import _course_lessons

    collections = {course: {} for course in _course_lessons}

    def add(course, topic, title, goal, board):
        unit = list(_course_lessons[course])[topic - 1]
        collections[course][title] = (unit, goal, board)

    def a(*args):
        add("CHMB41", *args)

    def b(*args):
        add("CHMB42", *args)

    a(1, "Ch 1 · Count bonds and electrons",
      "Oxidize ethanol. Draw every lone pair in the product. Which carbon changes from tetrahedral to trigonal?",
      _chain("CCO", ("PCC", "formula:C2H4O")))
    a(2, "Ch 2 · Make a carbon nucleophile",
      "Why can NaNH₂ remove the terminal alkyne H? The arrow combines deprotonation and attack on ethyl chloride.",
      _chain("C#C", ("acetylide alkylation", "?", "CCCl")))
    a(3, "Ch 3 · Rotate the carbon chain",
      "Hydrogenate but-1-ene. Draw the product down C2–C3 in Newman view. Compare anti and gauche methyl groups.",
      _chain("C=CCC", ("H2/Pd-C", "?")))
    a(4, "Ch 4 · Mirror-image challenge",
      "Follow the marked centre through azide substitution. Swap @ and @@ in M1 and rerun. How are the products related?",
      _chain("CC[C@@H](Br)C", ("NaN3", "?")))
    a(5, "Ch 5 · Remove one π bond",
      "Select a reduction that gives E-but-2-ene. Why does the molecular formula alone fail to distinguish E and Z?",
      _chain("CC#CC", ("?", "C/C=C/C"), choices="Lindlar reduction; dissolving metal reduction"))
    a(6, "Ch 6 · Reverse the orientation",
      "Use separate portions of propene. Match the polar and peroxide-initiated additions to the two bromides. "
      "A match means possible; inspect competing orientations before choosing a preferred product.",
      dict(version=1, layout="Freeform", nodes=[["C=CC", 20, 125], ["?", 375, 20], ["?", 375, 240]],
           arrows=[[0, None, 1, "HBr"], [0, None, 2, "HBr/ROOR"]], choices=""))
    a(7, "Ch 7 · Assemble Z-pent-2-ene",
      "Use the primary bromide to extend propyne. Choose the partial reduction that puts both carbon groups on one side.",
      _chain("CC#C", ("acetylide alkylation", "?", "CCBr"), ("?", "C/C=C\\CC"),
             choices="Lindlar reduction; dissolving metal reduction"))
    a(8, "Ch 8 · Construct a six-membered ring",
      "Find both new C–C bonds in the Diels–Alder adduct of butadiene and maleic anhydride. Which π bond remains?",
      _chain("C=CC=C", ("Diels-Alder", "?", "O=C1OC(=O)C=C1")))
    a(8, "Ch 8 · Conjugated diene competition",
      "Draw the two allylic resonance contributors. Compare 1,2 and 1,4 addition without inferring a yield.",
      _chain("C=CC=C", ("HBr (thermodynamic)", "?")))
    competition = _chain("CC(Cl)C", ("NaOEt", "?"))
    competition["arrows"][0].extend(["ethanol", "20"])
    a(9, "Ch 9 · Nucleophile or base?",
      "Find the ether and the alkene. Edit the temperature to 80 °C. Which pathway does the model now favor?",
      competition)
    a(10, "Ch 10 · Open, then oxidize",
      "Open propylene oxide with a methyl donor. After workup, oxidize the alcohol. Which path attacks the less "
      "hindered end and gives a ketone? The formula also permits an aldehyde.",
      _chain("CC1CO1", ("epoxide methyl opening", "?"), ("PCC", "formula:C4H8O")))
    a(11, "Final · Extend phenylacetylene",
      "Install a cyclohexylmethyl group, then choose a reduction that leaves the two large groups opposite.",
      _chain("C#Cc1ccccc1", ("acetylide alkylation", "?", "BrCC1CCCCC1"),
             ("?", "c1ccccc1/C=C/CC1CCCCC1"), choices="Lindlar reduction; dissolving metal reduction"))

    b(1, "L1 · Recover aromaticity",
      "Nitrate benzene. How many π electrons are in the product ring? Explain why proton loss restores aromaticity.",
      _chain("c1ccccc1", ("aromatic nitration", "?")))
    b(2, "L2 · Direct a second substitution",
      "Nitrate benzene, then brominate the intermediate. Locate the meta sites. Compare all displayed candidates.",
      _chain("c1ccccc1", ("aromatic nitration", "?"), ("Br2/FeBr3", "?")))
    b(3, "L3 · Molecular-ion isotope pair",
      "Which addition product can give a nearly equal M and M+2 pair at nominal m/z 108 and 110? "
      "Choose the reagent and explain the isotope clue.",
      _chain("C=C", ("?", "formula:C2H5Br"), choices="HBr; HCl"))
    b(4, "L4 · An IR mystery",
      "Oxidation removes the broad O–H band. A carbonyl and aldehydic C–H bands near 2720 and 2820 cm⁻¹ appear. "
      "Which of the two starting alcohols fits? Check the product in Spectroscopy.",
      _chain("?", ("PCC", "CCC=O"), starts="CCCO; CC(C)O"))
    b(5, "L5 · One six-proton singlet",
      "Predict the product before running. A single 6H singlet and two carbon environments favor which C₃H₆O isomer? "
      "The solver checks formula only; use symmetry to choose between answers.",
      _chain("?", ("PCC", "formula:C3H6O"), starts="CCCO; CC(C)O"))
    b(6, "L6 · Competing acyl substitutions",
      "Divide acetyl chloride between water and ammonia. Compare the leaving group and the new bond in each product.",
      dict(version=1, layout="Freeform", nodes=[["CC(=O)Cl", 20, 120], ["?", 370, 20], ["?", 370, 240]],
           arrows=[[0, None, 1, "acid chloride hydrolysis"], [0, None, 2, "acid chloride to amide"]], choices=""))
    b(7, "L7–8 · Assemble hexan-3-one",
      "Split propan-1-ol into two portions. Isolate dry propanal and prepare a Grignard reagent separately. "
      "Join them, work up, then oxidize. Trace the two sets of three carbons.",
      dict(version=1, layout="Freeform",
           nodes=[["CCCO", 20, 120], ["?", 340, 20], ["?", 340, 245], ["?", 660, 245],
                  ["?", 980, 20], ["CCC(=O)CCC", 1310, 20]],
           arrows=[[0, None, 1, "PCC"], [0, None, 2, "PBr3"], [2, None, 3, "Grignard formation"],
                   [1, 3, 4, "Grignard addition"], [4, None, 5, "?"]], choices="NaBH4; PCC"))
    b(7, "L7–8 · Add to a cyclic substituent",
      "Ethylmagnesium bromide attacks the ketone. Which carbon bears OH after workup? No face preference is assumed.",
      _chain("CC(=O)C1CCCC1", ("Grignard", "?", "CC[Mg]Br")))
    b(8, "L9 · Alkylate an enolate",
      "Assume acetone is converted to its enolate before methyl iodide is added. Locate the α carbon that makes the new bond.",
      _chain("CC(C)=O", ("enolate alkylation", "?", "CI")))
    b(8, "L9 · Aldol addition and dehydration",
      "Label donor and acceptor ethanal. Find the β-OH before dehydration and the conjugated double bond afterward. "
      "A drawing without E/Z is unspecified, not a third stereoisomer.",
      _chain("CC=O", ("aldol addition", "?", "CC=O"), ("aldol dehydration", "?")))
    b(9, "L10 · Self-Claisen condensation",
      "Use two portions of ethyl propanoate. After ethoxide loss and acid workup, which carbon lies between carbonyls?",
      _chain("CCOC(=O)CC", ("Claisen condensation", "?", "CCOC(=O)CC")))
    b(10, "L11 · Build a primary amine",
      "Use cyanide substitution followed by nitrile reduction. Which atom becomes the carbon attached to NH₂?",
      _chain("CCBr", ("NaCN", "?"), ("nitrile reduction", "?")))
    b(10, "L11 · Brominate pyrrole",
      "Compare attack next to nitrogen with attack one carbon farther away. Assume controlled monobromination.",
      _chain("c1cc[nH]c1", ("pyrrole bromination", "?")))
    b(11, "Review · Two methylene triplets",
      "A C₈H₁₀O product has five aromatic H, two CH₂ triplets and an exchangeable proton. "
      "Predict the hydration orientation that fits. Compare the alternative product in Spectroscopy.",
      _chain("C=Cc1ccccc1", ("?", "formula:C8H10O"), choices="BH3; H2O/H+"))
    b(12, "Review · Aromatic relay",
      "Fill three missing operations. Reduce the nitro group before cold diazotization, then replace N₂⁺ with Br.",
      _chain("c1ccccc1", ("?", "O=[N+]([O-])c1ccccc1"), ("?", "Nc1ccccc1"),
             ("?", "N#[N+]c1ccccc1"), ("Sandmeyer bromination", "?"),
             choices="aromatic nitration; aromatic nitro reduction; aniline diazotization"))
    return collections


def _chain(start, *steps, choices="", starts=""):
    nodes, edges = [[start, 20, 25]], []
    partners = []
    for i, (op, output, *extra) in enumerate(steps):
        nodes.append([output, 340 + 320*i, 25])
        partner = None
        if extra:
            partner = len(steps) + 1 + len(partners)
            partners.append([extra[0], 20 + 320*i, 225])
        edges.append([i, partner, i+1, op])
    return dict(version=1, nodes=nodes + partners, arrows=edges, choices=choices, starts=starts)


def _examples():
    branch = _chain("CCBr", ("NaOH", "?"), ("PCC", "CC=O"))
    branch["nodes"].append(["CC(=O)O", 660, 235])
    branch["arrows"].append([1, None, 3, "Jones primary alcohol oxidation"])
    hot = _chain("CC(Br)CC", ("NaOH", "?"))
    hot["arrows"][0].extend(["water", "80"])
    ester = _example()
    ester["layout"] = branch["layout"] = "Freeform"
    return {
        "Fill two gaps": ("Find the missing intermediate and the reagent that stops at ethanal.", _linear_example()),
        "Convergent ester": ("Prepare both partners before assembling ethyl acetate.", ester),
        "One alcohol, two products": ("Which shared alcohol can give both the aldehyde and the acid?", branch),
        "Find the starting material": ("Try each candidate start. Which one gives propanal?",
                                      _chain("?", ("PCC", "CCC=O"), starts="CCO; CCCO; CC(C)O")),
        "Formula clue": ("Find the C₂H₆O intermediate, then turn it into an aldehyde.",
                         _chain("CC=O", ("?", "formula:C2H6O"), ("PCC", "CC=O"), choices="NaBH4; PCC")),
        "Two reducing agents": ("Compare two routes to the same secondary alcohol. No face preference is assumed.",
                                _chain("CC(C)=O", ("?", "CC(C)O"), choices="NaBH4; LiAlH4")),
        "Substitution or elimination": ("Compare candidates for a secondary bromide. Change temperature and rerun.",
                                        hot),
        "SN2 inversion": ("Follow the substituted carbon. Inspect spatial inversion rather than relying on CIP letters.",
                          _chain("C[C@H](Br)CC", ("NaCN", "?"))),
        "Grignard addition": ("Track the methyl carbon from the partner through addition and workup.",
                              _chain("CC=O", ("Grignard", "?", "C[Mg]Br"))),
        "Epoxide opening": ("Inspect where methoxide attacks and which stereocentre survives.",
                            _chain("CC[C@H]1CO1", ("NaOMe", "?"))),
        "Hydroboration and oxidation": ("Locate the alcohol on propene, then oxidize it to propanal.",
                                        _chain("C=CC", ("BH3", "?"), ("PCC", "CCC=O"))),
        "Nitrile chain extension": ("Count carbons before and after cyanide substitution and hydrolysis.",
                                    _chain("CCBr", ("NaCN", "?"), ("nitrile hydrolysis", "CCC(=O)O"))),
        "Protect a carbonyl": ("Follow both glycol oxygens into the cyclic acetal.",
                               _chain("CC=O", ("ethylene glycol/H+", "?"))),
        "Beckmann rearrangement": ("Replay the ring expansion and locate nitrogen in the lactam.",
                                   _chain("ON=C1CCCCC1", ("Beckmann", "?"))),
        "Baeyer–Villiger migration": ("Compare the two possible migrating groups without assigning a yield.",
                                      _chain("CC(=O)C1CCCCC1", ("Baeyer-Villiger", "?"))),
        **_advanced(),
    }


def _advanced():
    def graph(nodes, edges, choices=""):
        return dict(version=1, layout="Freeform", nodes=nodes, arrows=edges, choices=choices)

    return {
        "Advanced · E/Z fork": (
            "Use two portions of the same alkyne. Choose reductions for Z and E separately. "
            "The ethyl bromide node represents two equivalents across the two alkylations.",
            graph([["C#C", 20, 20], ["CCBr", 160, 245], ["?", 340, 20], ["?", 670, 20],
                   ["CC/C=C\\CC", 1020, 20], ["CC/C=C/CC", 1020, 245]],
                  [[0, 1, 2, "acetylide alkylation"], [2, 1, 3, "acetylide alkylation"],
                   [3, None, 4, "?"], [3, None, 5, "?"]],
                  "Lindlar reduction; dissolving metal reduction")),
        "Advanced · Double Grignard": (
            "Mask the free OH. Use two equivalents of methylmagnesium bromide on the ester. "
            "The ketone is a transient intermediate, not an isolation step. Unmask the diol.",
            graph([["CC(O)CC(=O)OC", 20, 20], ["?", 350, 20], ["C[Mg]Br", 520, 245],
                   ["?", 690, 20], ["?", 1020, 20], ["CC(O)CC(C)(C)O", 1350, 20]],
                  [[0, None, 1, "TBS alcohol protection"], [1, 2, 3, "ester Grignard acyl substitution"],
                   [3, 2, 4, "Grignard addition"], [4, None, 5, "TBS deprotection"]])),
        "Advanced · Protect and extend": (
            "Protect the aryl ketone before Mg insertion, open ethylene oxide, then restore the carbonyl. "
            "Identify the two new side-chain carbons.",
            _chain("CC(=O)c1cccc(Br)c1", ("cyclic ketal protection", "?"), ("Grignard formation", "?"),
                   ("Grignard epoxide opening", "?", "C1CO1"),
                   ("cyclic ketal deprotection", "CC(=O)c1cccc(CCO)c1"))),
        "Advanced · Masked aldehyde": (
            "Protect an aldehyde before forming an organometallic partner. Couple it with ethanal, "
            "then recover the aldehyde. The new alcohol configuration is unspecified.",
            graph([["O=CCCCBr", 20, 20], ["?", 350, 20], ["?", 680, 20], ["CC=O", 680, 245],
                   ["?", 1010, 245], ["CC(O)CCCC=O", 1340, 245]],
                  [[0, None, 1, "cyclic acetal protection"], [1, None, 2, "Grignard formation"],
                   [3, 2, 4, "Grignard addition"], [4, None, 5, "cyclic acetal deprotection"]])),
        "Advanced · Build a biaryl": (
            "Prepare the pinacol boronate, then identify the two aryl carbons joined in the Suzuki step. "
            "Check that the nitrile and methoxy groups survive.",
            graph([["N#Cc1ccc(Br)cc1", 20, 20], ["CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C", 20, 245],
                   ["?", 400, 20], ["COc1ccc(I)cc1", 400, 245], ["COc1ccc(-c2ccc(C#N)cc2)cc1", 810, 245]],
                  [[0, 1, 2, "Miyaura borylation"], [3, 2, 4, "aryl pinacol boronate Suzuki coupling"]])),
        "Advanced · Convergent ketone": (
            "Prepare propanal and ethylmagnesium bromide separately. Join them after separating the aldehyde "
            "from the oxidant and water. After workup, oxidize the secondary alcohol to pentan-3-one.",
            graph([["CCCBr", 20, 20], ["?", 340, 20], ["CCC=O", 660, 20],
                   ["CCBr", 340, 245], ["?", 660, 245], ["?", 980, 20], ["CCC(=O)CC", 1300, 20]],
                  [[0, None, 1, "NaOH"], [1, None, 2, "?"], [3, None, 4, "Grignard formation"],
                   [2, 4, 5, "Grignard addition"], [5, None, 6, "?"]], "NaBH4; PCC")),
    }
