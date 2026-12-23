"""Local pericyclic preferences and narrowly scoped alternative ring templates."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

_ALKYNE_DA = rdChemReactions.ReactionFromSmarts(
    "[CH2:1]=[C:2]-[C:3]=[CH2:4].[C:5]#[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5]=[C:6]1")


def _alkyne_partner(m, partner, notes):
    """A two-carbon alkyne retains one pi bond. Restrict new diene termini to CH2."""
    from ._exam_workups import _row
    if (not partner.HasSubstructMatch(Chem.MolFromSmarts("C#C"))
            or partner.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
        return None
    diester = partner.HasSubstructMatch(Chem.MolFromSmarts("[CX4]OC(=O)C#CC(=O)O[CX4]"))
    if (any(len(Chem.GetMolFrags(g)) != 1 or g.GetRingInfo().NumRings()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   for a in g.GetAtoms()) for g in (m, partner))
            or sorted(a.GetAtomicNum() for a in partner.GetAtoms() if a.GetAtomicNum() != 6)
            != ([8] * 4 if diester else [])
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in partner.GetBonds()) != (3 if diester else 1)
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return []
    rows = {}
    reason = ("One alkyne π bond participates in the six-electron cycle. The second remains "
              "in the 1,4-cyclohexadiene. " + ("The two ester groups withdraw electron density from the alkyne."
              if diester else "An unactivated alkyne may require forcing conditions."))
    for product, in _ALKYNE_DA.RunReactants((m, partner)):
        Chem.SanitizeMol(product)
        text = Chem.MolToSmiles(product)
        row = _row(text, "Diels-Alder", "Diels-Alder", reason,
                   "No tetrahedral center is created at either terminal methylene.", {})
        row["sites"] = {a.GetIntProp("old_mapno"): (a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx"))
                        for a in product.GetAtoms() if a.HasProp("old_mapno")}
        rows.setdefault(text, row)
    if rows:
        notes.append(reason)
    return list(rows.values())


def _blocked_enyne(m, partner, medium, temperature):
    """An alkyne within the four-atom component would leave a six-ring allene."""
    return (medium in {"", "toluene", "benzene", "dcm", "ch2cl2"}
            and (temperature is None or 0 <= temperature <= 30)
            and len(Chem.GetMolFrags(m)) == 1 and not m.GetRingInfo().NumRings()
            and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                    and a.GetDegree() <= 2 for a in m.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 2
            and m.HasSubstructMatch(Chem.MolFromSmarts("[C]#[C]-[C]=[C]"))
            and Chem.MolToSmiles(partner) == "O=C1C=CC(=O)O1")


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


def _da_single_end(first, last):
    """Optional extra face plan when only one diene terminus has defined geometry."""
    if bool(first) != bool(last):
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
    if name == "photochemical 4pi closure":
        # Two exocyclic double bonds on adjacent ring carbons fix the
        # central single bond s-cis. No bridgehead double bonds.
        yield rdChemReactions.ReactionFromSmarts(
            "[CX3;!R:1]=[CX3;R1;r5,r6,r7:2]-@[CX3;R1;r5,r6,r7:3]=[CX3;!R:4]"
            ">>[C:1]1[C:2]=[C:3][C:4]1")
    elif name == "thermal 6pi closure":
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
