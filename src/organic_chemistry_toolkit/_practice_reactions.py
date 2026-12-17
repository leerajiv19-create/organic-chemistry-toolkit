"""Offline adaptations of checked subparts. The solver never imports the references."""

from dataclasses import dataclass

from rdkit import Chem


@dataclass(frozen=True)
class _Question:
    source: str
    prompt: str
    substrate: str
    reagent: str
    answers: tuple[str, ...]  # separate single-product alternatives, not coproducts
    explanation: str
    solvent: str = ""
    partner: str = ""
    major: bool = False


_QUESTIONS = (
    _Question("Exam · Fall 2015 1-5a", "Which alkene carbon receives bromine?",
              "CC1=CCCC1", "HBr", ("CC1(Br)CCCC1",),
              "Protonation at the less substituted end leaves a tertiary carbocation for bromide to attack.",
              major=True),
    _Question("Exam · Fall 2015 3-2a", "Predict the stereochemistry of the new three-membered ring.",
              "C/C=C/CC", "ICH2ZnI/ether", ("C[C@H]1C[C@@H]1CC", "C[C@@H]1C[C@H]1CC"),
              "Methylene adds from one face. The trans substituents stay trans; either face can react.",
              solvent="ether", major=True),
    _Question("Exam · Fall 2015 3-2b", "Which of the two bromides is displaced by cyanide?",
              "BrCC(C)(C)CCCBr", "NaCN", ("BrCC(C)(C)CCCC#N",),
              "Both sites are primary, but the adjacent quaternary carbon blocks backside attack at one end.",
              solvent="DMF", major=True),
    _Question("Exam · Fall 2015 3-5c", "Which alkene geometry follows from anti elimination?",
              "C[C@@H](F)[C@@H](Br)c1ccccc1", "KOtBu", ("F/C(C)=C/c1ccccc1",),
              "Align the departing Br and the adjacent H anti. This fixes the relative positions of F and phenyl.",
              solvent="tBuOH", major=True),
    _Question("Exam · Fall 2016 2a", "Does bromination give a meso product or an enantiomeric pair?",
              "CC/C=C/CC", "Br2", ("CC[C@H](Br)[C@H](Br)CC",),
              "Anti addition to this symmetric trans alkene gives a meso dibromide.", major=True),
    _Question("Exam · Fall 2016 2b", "Draw both products of anti addition to this cis alkene.",
              r"CC/C=C\C", "Br2", ("CC[C@H](Br)[C@@H](Br)C", "CC[C@@H](Br)[C@H](Br)C"),
              "Opening the bromonium ion from the opposite side gives two mirror-image products.", major=True),
    _Question("Exam · CHEM 3371 10a", "Which aromatic position is preferred for bromination?",
              "COc1ccc([N+](=O)[O-])cc1", "Br2/FeBr3", ("COc1ccc([N+](=O)[O-])cc1Br",),
              "The two equivalent sites ortho to methoxy are also meta to nitro. Both groups direct to these sites.",
              major=True),
    _Question("Exam · Spring 2018 14d", "Which double bond is reduced under these conditions?",
              "C/C=C/CCC(C)=O", "H2/Pd-C", ("CCCCCC(C)=O",),
              "The course model hydrogenates the alkene and leaves the ketone intact.", major=True),
    _Question("Textbook · Clayden 9.2", "Where does the vinyl group attach after Grignard addition and workup?",
              "O=C1CCC1", "Grignard", ("C=CC1(O)CCC1",),
              "Vinyl carbon attacks the carbonyl carbon. Workup protonates the alkoxide without opening the ring.",
              partner="C=C[Mg]Br"),
    _Question("Textbook · Clayden 9.2", "Follow the alkynyl carbon into the alcohol after workup.",
              "O=C(c1ccccc1)c1ccccc1", "Grignard", ("OC(C#Cc1ccccc1)(c1ccccc1)c1ccccc1",),
              "The carbon bound to magnesium forms the new bond. The triple bond survives the addition.",
              partner="Br[Mg]C#Cc1ccccc1"),
    _Question("Textbook · Clayden 10.8", "What does excess methyl Grignard give after workup of this lactone?",
              "O=C1OCCCC1", "Grignard", ("OCCCCC(C)(C)O",),
              "The first addition opens the ester ring. A second methyl adds to the ketone; workup gives a diol.",
              partner="C[Mg]I"),
    _Question("Textbook · Clayden 15.2", "Replace the leaving group with azide. Which bond forms?",
              "CC(=O)CBr", "NaN3", ("CC(=O)CN=[N+]=[N-]",),
              "A terminal nitrogen attacks the primary carbon bearing Br. The ketone remains intact."),
    _Question("Textbook · Clayden 15.3", "Which chloride is replaced in methanol?",
              "ClC1OCCCC1Cl", "MeOH", ("COC1OCCCC1Cl",),
              "The adjacent oxygen stabilizes positive charge at the reacting carbon. This check leaves stereo unspecified."),
    _Question("Textbook · Clayden 15.4", "What substitution product forms from the tertiary alcohol?",
              "CC(C)(C)O", "HBr", ("CC(C)(C)Br",),
              "Protonation converts OH into a water leaving group. Bromide traps the tertiary carbocation."),
    _Question("Textbook · Clayden 19.8", "What stereoisomer follows from syn dihydroxylation?",
              r"CC/C=C\CC", "OsO4", ("CC[C@H](O)[C@H](O)CC",),
              "The two hydroxyl groups add to the same face of the symmetric cis alkene, giving a meso diol."),
    _Question("Textbook · Clayden 22.10", "What alcohol follows from the ketone reduction step?",
              "O=C1CCCC1", "NaBH4", ("OC1CCCC1",),
              "Hydride adds at the carbonyl carbon and protonation gives cyclopentanol."),
)


def _reaction_library():
    from ._exam_practice import _exam_questions
    return (*_QUESTIONS, *_exam_questions())


def _comparison(question, report):
    """Compare the actual picker groups with the reference, preserving stereo and grouping."""
    expected = {(Chem.CanonSmiles(s),) for s in question.answers}
    shown = report.get("displayed_groups", report["candidates"].products)
    actual = {tuple(sorted(Chem.CanonSmiles(s) for s in group)) for group in shown}
    if actual == expected:
        return "Displayed products match the reference."
    if expected <= actual:
        return "The reference is included alongside additional products."
    return "The displayed products do not include the full reference."
