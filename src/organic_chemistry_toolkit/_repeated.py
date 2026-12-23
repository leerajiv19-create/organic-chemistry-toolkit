"""Bounded reactions that require multiple copies of a starting material or reagent."""

from rdkit import Chem

from ._exam_workups import _row
from ._reaction_audit import _ledger
from .planning import _reaction_outcomes


_CLAISEN = {"NaOMe then H3O+": "NaOMe", "NaOEt then H3O+": "NaOEt"}
_ALKYL = {"EtBr excess/NaOH": ("CCBr", "[Br-]"), "MeI excess/NaOH": ("CI", "[I-]")}
_ESTER = Chem.MolFromSmarts("[CX4]-[CX3](=O)-[O;X2]-[CX4]")


def _register(add):
    for key, base in _CLAISEN.items():
        add(key, "self-Claisen condensation",
            "The ester enolate attacks a second copy. Alkoxide leaves and base removes the "
            "proton between the carbonyls. Acid workup restores the neutral beta-keto ester.",
            "Two copies of one saturated open-chain ester with at least two alpha H; "
            "a saturated carbocyclic substituent is allowed. "
            "Match methoxide to methyl ester or ethoxide to ethyl ester.",
            "COC(=O)CC" if base == "NaOMe" else "CCOC(C)=O", "Claisen condensation")
    for key, (halide, _) in _ALKYL.items():
        label = key.split()[0]
        add(key + "|excess " + label + "/NaOH", "exhaustive N-alkylation",
            f"An amine attacks {halide} by SN2. Base removes an N–H proton if available. "
            "Repeated alkylation can leave a permanently charged nitrogen.",
            "One unhindered aliphatic amine. Reports the organic cation without its counterion. "
            "Hydrolysis, incomplete conversion and elimination may compete.",
            "N1CCCCC1", "exhaustive N-alkylation")


def _simple(mol, elements):
    return len(Chem.GetMolFrags(mol)) == 1 and all(
        a.GetAtomicNum() in elements and not a.GetIsotope() and not a.GetFormalCharge()
        and not a.GetNumRadicalElectrons() and not a.GetAtomMapNum() for a in mol.GetAtoms())


def _claisen(mol, key, medium, notes):
    """Leave ordinary alkoxide substitution available outside this narrow scope."""
    explicit = key in _CLAISEN
    base = _CLAISEN.get(key, key)
    methyl = base == "NaOMe"
    solvents = {"methanol", "meoh", "ch3oh"} if methyl else {"ethanol", "etoh", "ch3ch2oh"}
    if not explicit and (medium not in solvents or not mol.HasSubstructMatch(_ESTER)
                         or mol.HasSubstructMatch(Chem.MolFromSmarts("O1CC1"))
                         or not _simple(mol, {6, 8})):
        return None
    if medium not in solvents and not (explicit and not medium):
        notes.append("Use the matching alcohol as solvent. Acid is added only at workup.")
        return []
    matches = mol.GetSubstructMatches(_ESTER)
    # Ring membership matters at the reacting ester, not on an alkyl tail.
    # Lactones can open, and ring alpha carbons lack the second required H.
    if (len(matches) != 1 or not _simple(mol, {6, 8})
            or mol.GetAtomWithIdx(matches[0][1]).IsInRing()
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 2
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 1):
        notes.append("Self-condensation requires a single saturated ester outside a ring.")
        return []
    alpha, acyl, _, _, _ = matches[0]
    tail = "C(=O)O[CH3]" if methyl else "C(=O)O[CH2][CH3]"
    if not mol.HasSubstructMatch(Chem.MolFromSmarts(tail)):
        notes.append("Mismatched alkoxide: ester exchange can compete.")
        return []
    if mol.GetAtomWithIdx(alpha).GetTotalNumHs() < 2:
        notes.append("Need at least two alpha H: one to form the enolate and another to drive condensation.")
        return []
    report = _reaction_outcomes(mol, "Claisen condensation", mol, explain=True)
    if len(report["outcomes"]) != 1 or report["hit_match_cap"] or report["invalid_outcomes"]:
        return []
    product, = report["outcomes"][0]
    alcohol = "CO" if methyl else "CCO"
    neutral = Chem.MolFromSmiles(product)
    if _ledger([mol, mol], [neutral, Chem.MolFromSmiles(alcohol)]):
        notes.append("The two-ester condensation did not balance.")
        return []
    enolate = Chem.RWMol(neutral)
    centers = enolate.GetSubstructMatches(Chem.MolFromSmarts("O=C-[CX4;!H0]-C(=O)O"))
    if len(centers) != 1:
        return []
    center = centers[0][2]
    atom = enolate.GetAtomWithIdx(center)
    atom.SetFormalCharge(-1)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(False)
    Chem.SanitizeMol(enolate)
    steps = [{"template": "Deprotonated condensation product (carbon resonance form)",
              "product": Chem.MolToSmiles(enolate)},
             {"template": "Acid workup" if explicit else "Assumed acid workup", "product": product}]
    notes.append("Two ester copies give one beta-keto ester plus " + alcohol + " overall. "
                 "Base leaves the product deprotonated. " +
                 ("Acid workup specified." if explicit else
                  "Acid workup was not specified; the neutral candidate assumes subsequent protonation."))
    row = _row(product, "self-Claisen condensation", "Claisen condensation",
               "Removal of a proton between the two carbonyls drives condensation.",
               "No facial preference. The center between the carbonyls can enolize.",
               {"steps": steps, "substrate_copies": 2, "alcohol": alcohol, "workup_assumed": not explicit})
    row["sites"] = {1: (0, alpha), 2: (0, acyl)}
    return [row]


def _alkylate(mol, key, medium, notes):
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[N;X3;!a]"))
    if (medium not in {"", "water", "aqueous", "h2o", "etoh", "ethanol", "meoh", "methanol"}
            or not _simple(mol, {6, 7}) or len(sites) != 1
            or sum(a.GetAtomicNum() == 7 for a in mol.GetAtoms()) != 1):
        notes.append("Use a single neutral aliphatic amine and a compatible medium.")
        return []
    nitrogen = sites[0][0]
    n = mol.GetAtomWithIdx(nitrogen)
    if not n.GetDegree() or any(a.GetHybridization() != Chem.HybridizationType.SP3
                                or a.GetTotalNumHs() < 2 for a in n.GetNeighbors()):
        notes.append("Only methyl or methylene groups directly attached to nitrogen are supported.")
        return []
    halide, counterion = _ALKYL[key]
    equivalents = n.GetTotalNumHs() + 1
    graph = Chem.RWMol(mol)
    target = graph.GetAtomWithIdx(nitrogen)
    target.SetNumExplicitHs(0)
    target.SetNoImplicit(False)
    steps = []
    for turn in range(1, equivalents + 1):
        tail = nitrogen
        for _ in range(halide.count("C")):
            carbon = graph.AddAtom(Chem.Atom(6))
            graph.AddBond(tail, carbon, Chem.BondType.SINGLE)
            tail = carbon
        target.SetFormalCharge(1)
        Chem.SanitizeMol(graph)
        steps.append(dict(template=f"SN2 attack {turn}", product=Chem.MolToSmiles(graph)))
        if turn < equivalents:
            target.SetFormalCharge(0)
            Chem.SanitizeMol(graph)
            steps.append(dict(template="Base removes N–H proton", product=Chem.MolToSmiles(graph)))
    before = [mol] + [Chem.MolFromSmiles(halide)] * equivalents + [Chem.MolFromSmiles("[OH-]")] * (equivalents-1)
    after = [graph] + [Chem.MolFromSmiles(counterion)] * equivalents + [Chem.MolFromSmiles("O")] * (equivalents-1)
    if _ledger(before, after):
        notes.append("Alkylation inventory failed.")
        return []
    notes.append(f"Net check: {equivalents} {halide} and {equivalents-1} hydroxide consumed; "
                 f"{equivalents} {counterion} and {equivalents-1} water omitted from the cation drawing.")
    row = _row(steps[-1]["product"], "exhaustive N-alkylation", "exhaustive N-alkylation",
               "The tertiary amine still has a lone pair. The quaternary ion cannot attack again.",
               "No configuration assigned to new nitrogen stereocenters.",
               {"steps": steps, "halide_equivalents": equivalents, "counterion": counterion})
    row["sites"] = {1: (0, nitrogen)}
    return [row]
