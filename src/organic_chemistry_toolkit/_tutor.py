"""Progressive scaffolding and error classification for the original exam bank."""

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


_prompts = {
    "CHMB41": [
        "Count nonbonding electrons, then divide by two.",
        "Compare the number of electron-withdrawing substituents next to COOH.",
        "Sketch the two possible positions and count 1,3-diaxial contacts.",
        "Reverse the configuration at the one asymmetric carbon, leaving the bonds intact.",
        "Use (2C + 2 − H) / 2 for this hydrocarbon.",
        "Compare the number of carbon neighbours at each possible positive centre.",
        "On the new double bond put both added H atoms on the same side.",
        "Decide whether the two new hydrogens should be on opposite faces or the same face.",
        "After adding at the termini, locate the remaining π bond and check its geometry.",
        "Exchange the leaving group for the entering halide without adding carbon.",
        "Which event needs no solvent molecule as a reacting partner?",
        "Form the double bond at the original alcohol carbon without breaking C–C bonds.",
    ],
    "CHMB42": [
        "Count the ring π bonds. The in-plane lone pair is outside the π system.",
        "Draw the sigma complexes and avoid a cation on the carbon bearing COOH.",
        "Expand (a + b)² for two atoms with nearly equal isotope abundance.",
        "Which option contains both an O–H bond and a carbonyl?",
        "Link a two-carbon fragment and the isolated methyl through the remaining carbon.",
        "Count methyl, substituted aromatic and protonated aromatic carbon sets separately.",
        "Replace chloride at the acyl centre. Preserve the alcohol C–O bond.",
        "The new C–C bond joins the carbonyl carbon to the carbon formerly bonded to Mg.",
        "Draw resonance contributors: how many different oxygens can carry the negative charge?",
        "Keep the donor C=O. Convert the acceptor C=O to an alcohol without losing water.",
        "Compare the π electron count with and without the lone pair.",
        "Look for an aromatic nitrogen group that can undergo diazotization.",
    ],
    "CHMC42": [
        "Multiply fractional yields before converting back to a percentage.",
        "Cyanide contributes one carbon. Stop before adding water.",
        "An acetal requires activation of a poor leaving group and an incoming water molecule.",
        "Count the former carbonyl carbon, two oxygens and two methylenes around the ring.",
        "Compare the substitution at the carbon left with the unpaired electron.",
        "When Br is axial, check which adjacent axial position is occupied by methyl.",
        "Draw a chair with the aldehyde substituent equatorial and carry the Z geometry through.",
        "Identify whether the terminal lobes need same-direction or opposite-direction rotation.",
        "The product has six carbons. Keep the middle bond of the diene as a double bond.",
        "Identify the group used in the transmetalation step, not the catalyst.",
        "Connect the two ipso carbons directly, retaining the para substituent.",
        "The spot travels less far than the front, so the ratio must be below one.",
    ],
}


def _lesson_guess(card, bank):
    """Look up the second clue by course order; the bank is fixed, not shuffled."""
    group = [c for c in bank if c.course == card.course]
    return _prompts[card.course][group.index(card)]


def _priority(record):
    if not record:
        return 1, 0, 0
    return (0 if not record["latest"] else 2,
            record["correct"] / max(1, record["attempted"]), record["attempted"])


def _diagnosis(card, response):
    if not response:
        return "Skipped", "Try the first hint before attempting this question again."
    if card.alternatives:
        return "Concept", "Test your choice against this constraint: " + card.hint
    left, right = (Chem.MolFromSmiles(s) for s in (response, card.answer))
    if Chem.GetFormalCharge(left) != Chem.GetFormalCharge(right):
        return "Charge", "Check your proton transfers and the net charge after workup."
    a, b = (CalcMolFormula(m, separateIsotopes=True) for m in (left, right))
    if a != b:
        return "Composition", f"You drew {a}. Account for the atoms needed for {b}, including implicit H."
    for m in left, right:
        Chem.RemoveStereochemistry(m)
        for atom in m.GetAtoms():
            atom.SetAtomMapNum(0)
    if Chem.MolToSmiles(left) == Chem.MolToSmiles(right):
        return "Stereo", "The connectivity matches. Check wedges or alkene geometry; avoid extra stereo labels."
    return "Connectivity", "The formula matches. Recheck attachment positions, bond orders and ring closures."
