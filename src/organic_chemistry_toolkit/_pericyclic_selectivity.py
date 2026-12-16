"""Local pericyclic preferences and narrowly scoped alternative ring templates."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions


def _da_polar_score(mols, sites):
    """Normal demand: pair the donor-enriched terminus with the Michael beta carbon."""
    diene, partner = mols
    chain = [sites[i] for i in range(1, 5)]
    directions = set()
    ethers = Chem.MolFromSmarts("[O;X2;+0]-[CX4,SiX4]")
    donors = {i for i, _ in diene.GetSubstructMatches(ethers)}
    for pos, idx in enumerate(chain):
        atom = diene.GetAtomWithIdx(idx)
        if atom.IsInRing():
            return 0.0
        for neighbor in atom.GetNeighbors():
            if neighbor.GetIdx() not in chain:
                if neighbor.GetIdx() not in donors:
                    return 0.0
                # Donation at 1 or 3 enriches 4; donation at 2 or 4 enriches 1.
                directions.add(4 if pos % 2 == 0 else 1)
    if len(directions) != 1:
        return 0.0
    # A unique activated alkene may compete with an isolated alkene. Avoid
    # comparing two carbonyls, push-pull alkenes or extended conjugation.
    activated = partner.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=O"))
    if len(activated) != 1 or partner.HasSubstructMatch(Chem.MolFromSmarts("C#C")):
        return 0.0
    beta, alpha, carbonyl, _ = activated[0]
    for i in (alpha, beta):
        for n in partner.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() not in (alpha, beta, carbonyl) and not (
                n.GetAtomicNum() == 6 and n.GetHybridization() == Chem.HybridizationType.SP3
            ):
                return 0.0
    if {sites[5], sites[6]} != {alpha, beta}:
        return 0.0
    # Product ring traversal is 1-2-3-4-5-6-1.
    return 2.0 if sites[5 if directions == {4} else 6] == beta else 1.0


def _da_single_end(first, last, pair):
    """Optional extra face plan when only one diene terminus has defined geometry."""
    if pair and bool(first) != bool(last):
        end = 1 if first else 4
        ref = (first or last)[0][0]
        return (0, end, end, ref, ref, 1)
    return None


def _claisen_tendency(product):
    """Chair with a bulky pseudo-equatorial allylic alkyl group favors trans.

    Limit the tendency to terminal ketene acetals with no new tetrahedral
    configuration to resolve at either end of the forming sigma bond.
    """
    sites = {a.GetIntProp("old_mapno"): a.GetIdx() for a in product.GetAtoms()
             if a.HasProp("old_mapno")}
    pattern = Chem.MolFromSmarts(
        "[CX4]-O-[C;!R](=O)-[CH2;!R]-[C;!R]([CH3])([CH3])-[CH;!R]=[CH;!R]-"
        "[CH,C;X4;!R]([CX4])([CX4])"
    )
    for match in product.GetSubstructMatches(pattern):
        if match[4:6] + match[8:10] == tuple(sites[i] for i in (1, 6, 5, 4)):
            return "E"
    return None


def _pericyclic_extras(name, substrate):
    """Localized valence forms for aromatic reactants excluded by acyclic rules."""
    if name == "thermal 6pi closure":
        # N-substituted azonines: RDKit aromatizes the tetraene. Either
        # disrotatory sense of the folded all-cis segment gives cis fusion.
        ring = "[n;D3;+0;R1;r9:9]1" + "".join(f"[cH;R1:{i}]" for i in range(8, 0, -1)) + "1"
        if substrate.HasSubstructMatch(Chem.MolFromSmarts(ring)):
            for left, right in (("@", "@@"), ("@@", "@")):
                yield rdChemReactions.ReactionFromSmarts(
                    ring + f">>[N:9]1[CH:8]=[CH:7][C{left}H:6]2[CH:5]=[CH:4]"
                    f"[CH:3]=[CH:2][C{right}H:1]12"
                )
    elif name == "Cope rearrangement":
        # cis-Arylvinylcyclopropanes can reach a boat-like [3,3] geometry.
        # Open the strained shared bond; stop before ionic rearomatization.
        rule = (
            "[cH;R1:1]1[c;R1:2]([C@H;R1:3]2[CH2;R1:7][C@H;R1:4]2[CH:5]=[CH2:6])"
            "[c;R1:8][c;R1:9][c;R1:10][c;R1:11]1>>"
            "[CH:1]12[C:2](=[CH:3][CH2:7][CH:4]=[CH:5][CH2:6]2)[C:8]=[C:9][C:10]=[C:11]1"
        )
        for hand in (rule, rule.replace("@H", "@@H")):
            reaction = rdChemReactions.ReactionFromSmarts(hand)
            reaction.GetSubstructParams().useChirality = True
            yield reaction
