"""Aqueous hydroxide self-aldol with two copies of one unbranched carbonyl."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_ADD = "self-aldol addition"
_DRY = "self-aldol condensation"
_KEYS = (_ADD, _DRY)


def _register(add):
    for key in _KEYS:
        add(key, "aqueous base-catalyzed self-aldol",
            "The enolate of one copy attacks a second copy. Water protonates the alkoxide."
            + (" Heating permits E1cB dehydration to a conjugated carbonyl." if key == _DRY else ""),
            "One straight-chain alkanal or symmetric straight-chain ketone. Assume aqueous "
            "hydroxide; no equilibrium, extent or stereochemical preference.", "CCC=O", key)


def _site(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (6, 8)
                   or sum(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) > 2
                   for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return None
    hits = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4;H2,H3]-[CX3]=[OX1]"))
    if not hits:
        return None
    ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
    if len({ranks[a] for a, _, _ in hits}) != 1:
        return None
    a, c, o = hits[0]
    return {1: (0, a), 2: (0, c), 3: (0, o), 4: (1, c), 5: (1, o)}


def _predict(m, key, medium, temperature, notes):
    sites = _site(m)
    dry = key == _DRY
    if not sites or medium not in {"", "water", "aqueous", "h2o"}:
        notes.append("Expected aqueous hydroxide and one unbranched alkanal or symmetric "
                     "straight-chain ketone with at least two alpha hydrogens.")
        return []
    if dry and temperature is not None and temperature <= 25:
        notes.append("Cold or room temperature conflicts with the heated condensation model.")
        return []
    a, b, x = (slot * m.GetNumAtoms() + idx for slot, idx in
               (sites[1], sites[4], sites[5]))
    graph = Chem.RWMol(Chem.CombineMols(m, m))
    graph.ReplaceAtom(a, Chem.Atom(6))
    graph.ReplaceAtom(x, Chem.Atom(8))
    graph.AddBond(a, b, Chem.BondType.SINGLE)
    graph.GetBondBetweenAtoms(b, x).SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    aldol = Chem.MolToSmiles(graph)
    if dry:
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
        graph.RemoveAtom(x)
        Chem.SanitizeMol(graph)
    changes = {"self_aldol": True, "aldol": aldol, "formed_bonds": [(a, b)],
               "broken_bonds": [(b, x)] if dry else [],
               "bond_order_changes": [] if dry else [(b, x, 2, 1)],
               "net_inputs": Chem.MolToSmiles(m) + ".[OH-]",
               "coproducts": ["[OH-]", "O"] if dry else ["[OH-]"]}
    row = _row(Chem.MolToSmiles(graph), key, key,
               f"Alpha C[{a}] attacks carbonyl C[{sites[4][1]}] of copy two (ledger C[{b}]). "
               + ("A second deprotonation permits E1cB loss of hydroxide." if dry else
                  "Protonation gives the reversible beta-hydroxy adduct."),
               "No face, relative configuration or alkene geometry selected.", changes)
    row["sites"] = sites
    notes.append("Two copies; assume aqueous hydroxide, omitting sodium. Addition is reversible; "
                 "further reactions and stereoisomers are not ranked. "
                 + ("Assume heating for dehydration; hydroxide is regenerated with the "
                    "acceptor oxygen and one water remains." if dry else
                    "Stop at addition as requested; heating can promote dehydration."))
    return [row]


def _path(m, key, row):
    sites = _site(m)
    if not sites or row.sites != sites or key not in _KEYS or row.template != key or row.mechanism != key:
        raise ValueError("Inconsistent self-aldol sites or stage.")
    n = m.GetNumAtoms()
    a, b, x = sites[1][1], n + sites[4][1], n + sites[5][1]
    base = 2 * n
    state = Chem.CombineMols(Chem.CombineMols(m, m), Chem.MolFromSmiles("[OH-]"))
    path = _Replay(state, [a, base])
    c, o = sites[2][1], sites[3][1]

    def enolize(title):
        h = path.hydrogen(a)
        path.step(title, (base, (base, h), .35), ((a, h), (a, c), -.35), ((c, o), o, .35))

    enolize("Hydroxide removes an alpha H; draw the oxygen-centered enolate contributor")
    path.step("Attack the carbonyl of copy two and shift its pi pair to oxygen",
              (o, (o, c), .35), ((c, a), (a, b), .35), ((b, x), x, -.35))
    path.proton("Water protonates the alkoxide, regenerating hydroxide", base, x)
    if not path.matches(row.changes["aldol"], ["[OH-]"]):
        raise ValueError("Unexpected self-aldol intermediate.")
    dry = key == _DRY
    if dry:
        enolize("Remove a second alpha H to form the E1cB conjugate base")
        path.step("Form the conjugated double bond and release hydroxide",
                  (o, (o, c), .35), ((c, a), (a, b), .35), ((b, x), x, -.35))
    extras = ["[OH-]", "O"] if dry else ["[OH-]"]
    if (len(row.products) != 1 or not path.matches(row.products[0], extras)
            or row.changes["coproducts"] != extras
            or row.changes["net_inputs"] != Chem.MolToSmiles(m) + ".[OH-]"):
        raise ValueError("Unexpected self-aldol product or reagent ledger.")
    return path.steps
