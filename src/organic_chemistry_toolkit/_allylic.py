"""Conditional remote substitution on terminal tertiary allylic esters."""

from rdkit import Chem

from ._exam_workups import _row

_LABEL = "allylic fluoride displacement"
_SITE = Chem.MolFromSmarts("[CH2]=[CH]-[C;X4]([CX4])([CX4])-O-C(=O)-[CH3,$(C(F)(F)F)]")


def _register(add):
    add("KF|potassium fluoride", "SN2′",
        "Direct backside attack is blocked at the tertiary carbon. Fluoride can attack the "
        "other end of the allylic system as the pi bond moves and carboxylate leaves.",
        "Formal path for a terminal alkene adjacent to a tertiary acetate or trifluoroacetate. "
        "Requires available fluoride; ion pairing, solubility, elimination, ionization and acyl "
        "attack are unresolved. No predicted dominance. Potassium is shown only in replay.",
        "C=CC(CC)(CC)OC(C)=O", _LABEL)


def _predict(m, medium, notes):
    if medium not in {"", "dmf", "dmso", "mecn", "acetonitrile"}:
        notes.append("This formal displacement assumes available fluoride in a polar aprotic medium.")
        return []
    matches = m.GetSubstructMatches(_SITE)
    if (len(matches) != 1 or m.GetRingInfo().NumRings() or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() not in (6, 8, 9) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return []
    end, middle, center, _, _, oxygen, _, _, tail = matches[0]
    if any(a.GetAtomicNum() == 9 and a.GetNeighbors()[0].GetIdx() != tail
           for a in m.GetAtoms()) or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 2:
        return []
    graph = Chem.RWMol(m)
    graph.RemoveBond(center, oxygen)
    graph.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    graph.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    graph.GetBondBetweenAtoms(end, middle).SetBondType(Chem.BondType.SINGLE)
    graph.GetBondBetweenAtoms(middle, center).SetBondType(Chem.BondType.DOUBLE)
    graph.AddBond(end, graph.AddAtom(Chem.Atom(9)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    parts = sorted(Chem.GetMolFrags(graph, asMols=True), key=Chem.GetFormalCharge, reverse=True)
    reason = f"Fluoride attacks C[{end}] instead of crowded C[{center}]. The alkene shifts to C[{middle}]=C[{center}]."
    row = _row(Chem.MolToSmiles(parts[0]), "SN2′", _LABEL, reason,
               "No E/Z or facial preference assigned.",
               {"broken_bonds": [(center, oxygen)], "formed_bonds": [(end, "F")],
                "bond_order_changes": [(end, middle, 2, 1), (middle, center, 1, 2)]})
    row["products"] = tuple(Chem.MolToSmiles(p) for p in parts)
    row["sites"] = {i: (0, a) for i, a in enumerate((end, middle, center, oxygen), 1)}
    return [row]


def _path(m, row):
    from ._carbonyl_flow import _Replay

    end, middle, center, oxygen = (row.sites[i][1] for i in range(1, 5))
    fluoride = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[F-].[K+]")), None)
    path.step("Remote fluoride attack, pi bond shift and carboxylate departure",
              (fluoride, (fluoride, end), 0.35),
              ((end, middle), (middle, center), -0.35), ((center, oxygen), oxygen, 0.35))
    if len(row.products) != 2 or not path.matches(row.products[0], [row.products[1], "[K+]"]):
        raise ValueError("Expected both the allylic fluoride and the carboxylate salt.")
    return path.steps
