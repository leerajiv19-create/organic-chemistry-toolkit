"""Editable Retro exercises. Only the question and search limits go to the planner."""

from dataclasses import dataclass


@dataclass(frozen=True)
class _Exercise:
    target: str
    stock: str
    steps: int
    hint: str
    ahead: int = 1
    trace: bool = True
    profiles: tuple = ()
    exclude: str = ""
    diverse: bool = False
    prefer: bool = False


_reduction = ("ethylene glycol/H+", "NaBH4", "H2O/H+")
_levels = {
    "Beginner": {
        "Oxidize an alcohol to butanone": _Exercise(
            "CCC(C)=O", "CCC(O)C", 1,
            "Which carbon bears OH in the starting material? Find that same carbon in the ketone."),
        "Make ethyl propanoate": _Exercise(
            "CCOC(=O)CC", "CCC(=O)O; CCO", 1,
            "Cut the bond between the carbonyl carbon and the single-bonded oxygen. Which piece supplies ethyl?"),
        "Compare ester routes": _Exercise(
            "CCOC(C)=O", "CC(=O)O; CCO; CCC(C)=O", 1,
            "Compare joining an acid and an alcohol with inserting oxygen into a ketone.",
            trace=False, diverse=True),
        "Check E/Z geometry": _Exercise(
            "C/C=C/C", "CC#CC", 1,
            "Choose the reduction that puts the methyl groups on opposite sides. Then change the target to Z.",
            trace=False),
        "Trace a carbon bond": _Exercise(
            "CC(O)CC", "CC=O; CCBr", 2,
            "Break the bond from the alcohol carbon to the ethyl group. Which fragment must become a nucleophile?",
            trace=False),
        "Meet at a primary alcohol": _Exercise(
            "CCC=O", "CCCOC(C)=O", 2,
            "Which fragment from ester cleavage has the three carbons needed for the aldehyde?", trace=False),
    },
    "Intermediate": {
        "Build pentanal from ethyne": _Exercise(
            "CCCCC=O", "C#C; CCCBr", 2,
            "Join two and three carbons. Which end of the terminal alkyne must become the aldehyde?"),
        "Make a fused epoxide": _Exercise(
            "C1CC[C@H]2O[C@H]2C1", "BrC1CCCCC1", 2,
            "Remove oxygen from the three-membered ring on paper. How can the bromide give that alkene?"),
        "Add methyl to a cyclic ketone": _Exercise(
            "CC1(O)CCCC1", "OC1CCCC1; C[Mg]Br", 2,
            "Why must the ring alcohol be oxidized before the methyl reagent is introduced?"),
        "Trace carbon from labelled CO2": _Exercise(
            "CCC[13C](=O)O", "CCCCl; O=[13C]=O", 2,
            "Follow carbon-13 into the acid. Replace only the gas with unlabelled CO2 and repeat.",
            ahead=0, profiles=("Mg/ether", "CO2/H3O+")),
        "Ester from two branches": _Exercise(
            "CCOC(C)=O", "CCBr; CC#N", 3,
            "Prepare the acid and alcohol independently. Compare total steps with the longest branch.", trace=False),
        "Share an intermediate": _Exercise(
            "CCOC(C)=O", "CCBr", 3,
            "Can two portions of the same alcohol supply both halves of this ester?", trace=False),
        "Prepare the amine partner": _Exercise(
            "CC(=O)NCC", "CCOC(C)=O; CCBr", 2,
            "Which ethyl group leaves the ester, and where does the one attached to nitrogen come from?",
            ahead=2, trace=False),
        "Move a terminal double bond": _Exercise(
            "C/C=C/CC", "C=CCCC", 1,
            "Compare the position and geometry of the double bond before and after isomerization.", trace=False),
        "Inspect a competing site": _Exercise(
            "CC(C)c1cccc(Br)c1", "CC(C)c1ccccc1", 1,
            "Compare the requested position with the favored positions. Try Skip disfavored steps.",
            trace=False, prefer=True),
        "Couple an aryl iodide": _Exercise(
            "COc1ccc(-c2ccccc2)cc1", "COc1ccc(I)cc1; OB(O)c1ccccc1", 1,
            "Find the new bond between rings. Identify the two atoms that carried iodine and boron.", ahead=0),
    },
    "Advanced": {
        "Build Z-3-hexene from ethyne": _Exercise(
            r"CC/C=C\CC", "C#C; CCBr", 3,
            "Use two portions of bromoethane. Install both ethyl groups before setting the alkene geometry."),
        "Retain a stereocenter and set Z geometry": _Exercise(
            r"C[C@H](F)C/C=C\CC", "C[C@H](F)CC#C; CCBr", 2,
            "Track the fluorinated center separately from the new alkene. Reverse just the starting center and retry."),
        "Build a substituted cyclohexene": _Exercise(
            "CC1=CCCCC1", "OC1CCCCC1; C[Mg]Br", 3,
            "Work back from dehydration of a tertiary alcohol. Which other alkene can compete?"),
        "Protect a longer aldehyde": _Exercise(
            "CC(O)CCC=O", "CC(=O)CCC=O", 3,
            "Which carbonyl must be hidden from borohydride? Check for cyclization after release.",
            trace=False, profiles=_reduction),
        "Protect during ester reduction": _Exercise(
            "OCCC=O", "CCOC(=O)CC=O", 3,
            "Strong hydride can also reduce the aldehyde. Plan when to protect and restore it.", trace=False),
        "Protect an alcohol": _Exercise(
            "CC(O)CCO", "O=CCCO; C[Mg]Br", 3,
            "Find the proton that would consume the carbon nucleophile before addition.", trace=False),
        "Protect an aldehyde": _Exercise(
            "CC(O)CC=O", "CC(=O)CC=O", 3,
            "Reduce the ketone while retaining the more reactive aldehyde.", trace=False, profiles=_reduction),
        "Add to a ketone beside an aldehyde": _Exercise(
            "CCC(C)(O)CCCCC=O", "CC(=O)CCCCC=O; CC[Mg]Br", 3,
            "Which carbonyl should react with ethyl? Check whether the protective group survives workup.",
            profiles=("ethylene glycol/H+", "Grignard", "H2O/H+")),
        "Retain a ketone": _Exercise(
            "CC(=O)CCCCCO", "CC(=O)CCCCC(=O)OC", 3,
            "Distinguish the ketone to keep from the ester to reduce.", trace=False),
        "Recover dienophile geometry": _Exercise(
            "C[C@H]1CC=CC[C@@H]1C", "C=CC=C; C/C=C/C", 1,
            "Identify the two new ring bonds. What relationship between the methyl groups must survive?", trace=False),
        "Recover alkene from a bromoether": _Exercise(
            "CO[C@@H](C)[C@@H](C)Br", "C/C=C/C", 1,
            "Use the relative configuration of Br and OMe to infer the starting alkene.", ahead=0, trace=False),
        "Close a ring from a diol": _Exercise(
            "CC1(C)CCC(C)(C)c2ccccc21", "c1ccccc1; CC(C)(O)CCC(C)(C)O", 1,
            "Locate both new bonds to the aromatic ring. Count the atoms in the newly closed ring.", trace=False),
        "Prepare a boronate partner": _Exercise(
            "COc1ccc(-c2ccc(C#N)cc2)cc1",
            "COc1ccc(I)cc1; N#Cc1ccc(Br)cc1; CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C", 2,
            "One aryl halide must become a boronate before coupling. Which substituents survive?", ahead=0),
    },
    "Challenge": {
        "Converge on ethyl pentanoate": _Exercise(
            "CCOC(=O)CCCC", "CCCC(=O)O; CCBr; O=C=O", 6,
            "Build a five-carbon acid from a four-carbon acid and CO2. Compare using ethyl bromide "
            "directly with preparing ethanol separately. Which route joins two prepared branches?",
            diverse=True),
        "Extend an acid and make an amide": _Exercise(
            "CNC(=O)CCCC", "CCCC(=O)O; CN; O=C=O", 5,
            "Account for all six carbons. Which carbon becomes the new carbonyl, and which stays on nitrogen?"),
        "Open an epoxide while retaining an aryl ketone": _Exercise(
            "CC(=O)c1cccc(CCO)c1", "CC(=O)c1cccc(Br)c1; C1CO1", 4,
            "Protect the aryl ketone before magnesium insertion. Which two side-chain carbons come from the epoxide?"),
        "Add twice to a hydroxy ester": _Exercise(
            "CC(O)CC(C)(C)O", "CC(O)CC(=O)OC; C[Mg]Br", 4,
            "Protect the free OH. Count two methyl additions; the intervening ketone is a formal intermediate."),
        "Prepare both amide partners": _Exercise(
            "CCCC(=O)NCC", "C=CCC(=O)OCC; CCBr", 4,
            "Prepare the amine in two operations while reducing the alkene on a separate branch.",
            exclude="halide to primary amine"),
        "Mask before metal insertion": _Exercise(
            "CC(O)CCCC=O", "O=CCCCBr; CC=O", 4,
            "The halide also contains an electrophile. When must the aldehyde be hidden?", trace=False),
        "Recover both alkene partners": _Exercise(
            "C[C@@H]1[C@@H](C)[C@@H](C)C=C[C@H]1C", "C/C=C/C=C/C; C/C=C/C", 1,
            "Use all four stereocenters to recover the diene and dienophile geometry.", ahead=0, trace=False),
        "Alkylate a cyclic keto ester": _Exercise(
            "CCCC1CCCC1=O", "CCOC(=O)CCCCC(=O)OCC; CCCBr", 3,
            "Identify the ring closure, the alkylation site and the carbon lost on decarboxylation."),
        "Fuse rings by conjugate addition": _Exercise(
            "CC1CC(=O)CC2CCCC(=O)C12", "O=C1CCCCC1; CC=CC(C)=O", 4,
            "Find the shared ring bond and the acceptor for conjugate addition. Trace both carbonyls."),
    },
}
