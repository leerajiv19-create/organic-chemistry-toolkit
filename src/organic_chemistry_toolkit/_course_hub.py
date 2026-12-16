"""Short study prompts for the dashboard's existing course forms."""

from html import escape


# Each entry pairs a principle with a worked illustration and a transfer question.
_GUIDES = {
    "CHMB41": {
        "1 · Bonding and molecular structure": (
            "Count electron regions before assigning geometry. A multiple bond occupies one region.",
            "In methanal the carbon has two C–H bonds and one C=O region, so its bonds lie in a plane.",
            "How does the carbon geometry change on conversion to methanol?",
        ),
        "2 · Acids and bases": (
            "Compare the conjugate bases: stabilizing the negative charge makes proton loss easier.",
            "Acetate spreads charge over two oxygens. Ethoxide lacks that second site, so ethanol is less acidic.",
            "What happens if an electron-withdrawing group moves farther from the charge?",
        ),
        "3 · Naming and conformations": (
            "A rotation changes the view of a carbon skeleton without changing its connections.",
            "Look down the central bond of butane. Placing the methyl groups opposite gives the anti conformer.",
            "Can a chair flip change a cis relationship? Track up and down separately from axial and equatorial.",
        ),
        "4 · Stereoisomers": (
            "Compare connectivity first, then test whether the mirror images can be superimposed.",
            "At C2 of butan-2-ol, oxygen outranks carbon. Ethyl beats methyl at the next shell; H ranks last.",
            "What changes in your clockwise reading if H points toward you?",
        ),
        "5 · Alkenes and unsaturation": (
            "A ring and a double bond each remove two hydrogens relative to an open-chain alkane.",
            "Cyclohexane and hexene share a formula. Only the alkene has a π bond, so the formula cannot choose.",
            "Does each alkene carbon carry two distinct groups, as required for E/Z?",
        ),
        "6 · Alkene additions": (
            "For ionic addition of HX, draw both protonation paths and compare the resulting carbocations.",
            "In 2-methylpropene, protonating the terminal carbon places positive charge at the tertiary center.",
            "Which carbon accepts the halide? Would a bridged intermediate permit the same approach?",
        ),
        "7 · Alkynes and synthesis": (
            "A terminal acetylide can form a C–C bond by backside displacement at an accessible carbon.",
            "Disconnect pent-2-yne beside the triple bond on the methyl side: a four-carbon acetylide can supply the rest.",
            "Why would a tertiary electrophile be a poor partner for this displacement?",
        ),
        "8 · Conjugation and cycloaddition": (
            "Adjacent p orbitals permit delocalization. A conjugated diene must also reach s-cis for a Diels–Alder reaction.",
            "Label the diene ends. Each bonds to one end of ethene, leaving a double bond between the inner diene carbons.",
            "What would a ring locking the diene s-trans prevent?",
        ),
        "9 · Substitution and elimination": (
            "SN2 needs backside access; typical E2 needs an anti-periplanar β hydrogen.",
            "At a methyl halide there is no β carbon. Elimination cannot compete through an E2 pathway.",
            "After SN2 inversion, why must you rank the product groups again before assigning R/S?",
        ),
        "10 · Alcohols, ethers and epoxides": (
            "Opening a three-membered ether releases ring strain. Activation changes which carbon is most accessible electronically.",
            "With a strong nucleophile under basic conditions, draw backside attack at the less hindered epoxide carbon and break its C–O bond.",
            "Which carbon still carries the oxygen after protonation?",
        ),
        "Final review · Mechanisms and synthesis": (
            "Use intermediates to decide which alternative products are plausible.",
            "A free carbocation may rearrange by a neighboring hydride shift. Concerted substitution has no such intermediate.",
            "Which bond supplies the migrating electron pair, and where does positive charge end up?",
        ),
    },
    "CHMB42": {
        "1 · Aromaticity": (
            "Test for a planar, continuously conjugated ring before applying the 4n + 2 π-electron rule.",
            "In the cyclopentadienyl anion the lone pair joins two π bonds in the ring, giving an aromatic sextet.",
            "What breaks the conjugated loop in neutral cyclopentadiene?",
        ),
        "2 · Electrophilic aromatic substitution": (
            "Compare the positive-charge positions in the intermediates from ortho, meta and para attack.",
            "In anisole, oxygen can donate a lone pair to stabilize the ortho and para intermediates.",
            "Does directing a reaction toward ortho and para always mean the ring reacts faster than benzene?",
        ),
        "3 · Mass spectrometry": (
            "Separate isotope peaks of one ion from fragments formed by bond cleavage.",
            "For a singly charged ion with one chlorine, the heavier chlorine isotope gives a smaller peak two mass units higher.",
            "Would a fragment that lost the chlorine keep this distinctive pair?",
        ),
        "4 · Infrared spectroscopy": (
            "A vibrational band requires a changing dipole. Use band shape together with position.",
            "Both a ketone and a carboxylic acid have a carbonyl stretch. A very broad acid O–H envelope helps distinguish them.",
            "Is the expected region actually visible before you call a band absent?",
        ),
        "5 · NMR and symmetry": (
            "Group equivalent nuclei before predicting signals. Overlap can hide distinct environments.",
            "In acetone the two methyl groups are symmetry-related, so their protons give one signal in ordinary solution.",
            "Which equivalence is lost if you replace one methyl group with ethyl?",
        ),
        "6 · Carboxylic acid derivatives": (
            "Nucleophilic acyl substitution proceeds through addition and collapse when a group can depart.",
            "In ester hydrolysis under basic conditions, hydroxide adds, alkoxide leaves and proton transfer gives carboxylate.",
            "Why is displacement of an amide nitrogen harder under comparable conditions?",
        ),
        "7–8 · Aldehydes, ketones and carbon donors": (
            "Carbonyl addition converts the planar electrophilic carbon into a tetrahedral center.",
            "Adding a methyl carbon donor to ethanal joins that carbon to the carbonyl carbon. Protonation gives propan-2-ol.",
            "Which groups at the new alcohol carbon are identical?",
        ),
        "9 · Alpha hydrogens and enolates": (
            "Removing an α hydrogen can delocalize negative charge onto the carbonyl oxygen.",
            "Between two ketone groups a methylene can form an enolate with resonance contributors placing charge on either oxygen.",
            "How many distinct α positions remain if both sides of a simple ketone are identical?",
        ),
        "10 · Aldol and Claisen reactions": (
            "Both reactions can join an enolate carbon to a carbonyl carbon. Check for a leaving group on the acceptor.",
            "An aldehyde acceptor can give a β-hydroxy carbonyl after protonation. An ester can expel alkoxide to restore C=O.",
            "Which oxygen becomes the hydroxyl group in the aldol addition product?",
        ),
        "11 · Amines and heterocycles": (
            "Basicity depends on whether protonation consumes a lone pair needed for aromaticity.",
            "Pyridine has an in-plane lone pair outside its aromatic π system. Pyrrole uses its nitrogen lone pair in the ring sextet.",
            "Which nitrogen can accept a proton while retaining the sextet?",
        ),
        "Midterm review · Spectral unknowns": (
            "Use independent observations to eliminate candidates, then predict all remaining signals.",
            "A coupled triplet and quartet with matching coupling constants suggest an ethyl fragment. Integration tests that assignment.",
            "What second observation would locate the fragment next to oxygen?",
        ),
        "Midterm review · Aromatic synthesis": (
            "Directing effects depend on the substituents present at the moment of substitution.",
            "An alkyl group directs ortho/para. Oxidizing a suitable side chain to a carboxyl group first changes the direction to meta.",
            "Which order gives access to your target, and which positional isomers could compete?",
        ),
    },
    "CHMC42": {
        "Start here · learning outcomes": (
            "Connect a structural prediction to a mechanism and a measurement that could challenge it.",
            "For a ketone reduction, predict loss of the carbonyl band. That observation alone cannot establish which face reacted.",
            "What additional evidence would distinguish the possible stereoisomers?",
        ),
        "Predict · reagents and competing pathways": (
            "Compare accessible reaction sites and geometries before ranking competing pathways.",
            "A crowded secondary halide can hinder backside substitution yet still expose a β hydrogen to a base.",
            "Which observation would separate substitution from elimination?",
        ),
        "Verify · formula, combustion and balance": (
            "Atom counts and net charge must balance independently. Neither check establishes connectivity.",
            "Ethanol and dimethyl ether pass the same elemental formula test, but only ethanol contains an O–H bond.",
            "Which spectral feature could distinguish those candidates?",
        ),
        "28 · Retrosynthesis and route analysis": (
            "Work back from the target bond, then replay each proposed step forward from available structures.",
            "For a β-hydroxy ketone, cut between the α and β carbons. Restore the acceptor carbonyl at the former alcohol site.",
            "Can both fragments form enolates, and how would that complicate the forward route?",
        ),
        "23 · Chemoselectivity and protection": (
            "Compare the desired transformation against every other reactive group across the whole sequence.",
            "Masking a ketone as an acetal can prevent nucleophilic addition there. An acidic step may remove that protection early.",
            "Can you change step order to avoid installing and removing a protecting group?",
        ),
        "24 & 37 · Polar and radical selectivity": (
            "Identify whether an electron pair moves together or a single electron moves. The relevant intermediates differ.",
            "Allylic hydrogen abstraction leaves a radical delocalized over two carbons. Draw both contributors before locating possible capture sites.",
            "What evidence would justify favoring one site rather than just listing both?",
        ),
        "32 · Cyclic stereoselectivity": (
            "A chair flip exchanges axial and equatorial positions while preserving which groups point up.",
            "For cyclohexane E2, draw the leaving group axial. Only adjacent axial hydrogens pointing the opposite way fit the anti geometry.",
            "Does the lowest-energy chair actually have the geometry needed for reaction?",
        ),
        "33 · Acyclic stereoselectivity": (
            "Different conformations can expose opposite carbonyl faces. State the coordination assumptions behind the model.",
            "An adjacent oxygen and a carbonyl oxygen can bind one metal center. Draw that constrained arrangement before comparing attack trajectories.",
            "Which assumption fails if the neighboring oxygen cannot coordinate?",
        ),
        "34 & 35 · Pericyclic reactions": (
            "Concerted cyclic electron motion needs compatible orbital phases. Count the participating electrons and specify heat or light.",
            "For thermal closure of a four-π system, turn both ends in the same rotational sense. Track the terminal substituents through that motion.",
            "How would the allowed rotation change under photochemical excitation?",
        ),
        "40 · Organometallic reactions": (
            "Track the carbon attached to the metal separately from the catalyst and its ligands.",
            "In a Suzuki coupling, mark the aryl carbon bearing halogen and the carbon bearing boron. Reductive elimination connects those fragments.",
            "Which step delivers the second carbon fragment to the catalyst?",
        ),
        "Mechanisms · electron flow": (
            "Start each curved arrow at electrons. Use a full head for a pair and a fishhook for one electron.",
            "For attack at a carbonyl, draw a pair toward carbon and shift the π pair to oxygen to preserve carbon's octet.",
            "Where does the formal charge move before protonation?",
        ),
        "Lab · methods, planning and reporting": (
            "Separate time spent reacting from isolation, analysis and reporting. Scaling amounts need not scale elapsed time.",
            "If two steps use the same instrument, reserve separate slots and identify a justified stopping point before the second run.",
            "Which observations would you record to support a change from a published procedure?",
        ),
        "Lab · identity and purity": (
            "Identity and purity need different evidence. Two components may coelute in a chromatogram.",
            "A single GC peak can coexist with an unexpected NMR signal. Check residual solvent and possible overlapping components.",
            "What independent measurement would test your proposed assignment?",
        ),
        "Practice and validation": (
            "A correct product does not by itself establish a mechanism or preference.",
            "If two paths reach the same alcohol, compare their predicted stereochemistry before using the product as evidence.",
            "Which result would rule out your first explanation?",
        ),
    },
}


def _course_hub(w, course, topic, example, practice):
    """Observe the directory selectors in place and open course practice on demand."""
    guides = _GUIDES[course]
    guide = w.HTML(layout=w.Layout(width="100%", min_width="0"))
    overview = ""
    if course == "CHMC42":
        from .chmc42 import course_map

        lectures = [title for title in guides if title[0].isdigit()]
        outcomes = course_map()
        overview = (
            f"<details><summary>{len(lectures)} lecture topics · {len(outcomes)} learning outcomes</summary>"
            + "<ul>" + "".join(f"<li>{escape(title)}</li>" for title in lectures) + "</ul><ol>"
            + "".join(
                f"<li><b>{escape(row.outcome)}</b> · {escape(row.your_task)}</li>"
                for row in outcomes.itertuples()
            )
            + "</ol></details>"
        )

    def refresh(*_):
        if topic.value is None:
            guide.value = ""
            return
        theory, worked, review = guides[topic.value]
        selection = escape(example.label or "Choose an example")
        guide.value = (
            '<div style="white-space:normal;overflow-wrap:anywhere;line-height:1.5">'
            f"<b>{escape(topic.value)}</b> · {escape(theory)}"
            f"<details><summary>Worked example</summary>{escape(worked)}</details>"
            f"<details><summary>Review question</summary>{escape(review)}</details>"
            f"{overview}<b>Try it:</b> {selection} · Predict first, then compare with the result.</div>"
        )

    topic.observe(refresh, names="value")
    example.observe(refresh, names="label")
    refresh()

    launch = w.Button(description=f"Practice {course}", layout=w.Layout(width="auto", max_width="100%"))
    quiz = w.VBox(layout=w.Layout(width="100%", min_width="0"))

    def toggle(_):
        if not quiz.children:
            content = practice(course)
            if content is None:  # A navigation callback may open practice elsewhere.
                return
            quiz.children = (content,)
            quiz.layout.display = "none"
        show = quiz.layout.display == "none"
        quiz.layout.display = "" if show else "none"
        launch.description = "Hide practice" if show else f"Practice {course}"

    launch.on_click(toggle)
    return w.VBox([guide, launch, quiz], layout=w.Layout(width="100%", min_width="0", align_items="flex-start"))
