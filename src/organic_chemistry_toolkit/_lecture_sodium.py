"""CHMB41 7, pp. 32–33: a fixed mixed fishhook/pair exercise."""

from collections import Counter

from rdkit import Chem

from .electron_flow import _check_path, _fragments, _inventory, _mapped_state, _point


# Five independently drawn Lewis states. Only the two mobile protons are
# explicit. Map numbers are one greater than the zero-based arrow indices.
_STATES = (
    "[CH3:1][C:2]#[C:3][CH3:4].[Na:5].[Na:6].[NH2:7][H:9].[NH2:8][H:10]",
    "[CH3:1][C-:2]=[C:3][CH3:4].[Na+:5].[Na:6].[NH2:7][H:9].[NH2:8][H:10]",
    "[CH3:1][C:2]([H:9])=[C:3][CH3:4].[Na+:5].[Na:6].[NH2-:7].[NH2:8][H:10]",
    "[CH3:1][C:2]([H:9])=[C-:3][CH3:4].[Na+:5].[Na+:6].[NH2-:7].[NH2:8][H:10]",
    "[CH3:1]/[C:2]([H:9])=[C:3]([H:10])/[CH3:4].[Na+:5].[Na+:6].[NH2-:7].[NH2-:8]",
)

_MOVES = (
    ("Add one electron and split one π pair to draw the radical anion", 1,
     [(4, 1, .32), ((1, 2), 1, -.4), ((1, 2), 2, .4)]),
    ("Protonate the anionic carbon with ammonia, leaving a vinyl radical", 2,
     [(1, (1, 8), .32), ((6, 8), 6, -.32)]),
    ("Pair a second electron with the vinyl radical to form the vinyl anion", 1,
     [(5, 2, .32)]),
    ("Protonate the vinyl anion with a second ammonia molecule on the E path", 2,
     [(2, (2, 9), .32), ((7, 9), 7, -.32)]),
)


def _layout(state):
    """Keep the two donors on opposite sides with a clear path to each carbon."""
    ends = ((-2.25, 0), (2.25, 0)) if state == 0 else ((-1.5, 1.3), (1.5, -1.3))
    return [ends[0], (-.75, 0), (.75, 0), ends[1], (-4.6, 1.0), (4.6, -1.0),
            (-4.6, -1.3), (4.6, 1.3), (-1.5 if state >= 2 else -3.1, -1.3),
            (1.5 if state >= 4 else 3.1, 1.3)]


def _state(text):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(text, params)
    indices = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms()}
    order = [indices[i+1] for i in range(mol.GetNumAtoms())]
    mol = Chem.RenumberAtoms(mol, order)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol


def _report(name, snapshots):
    import pandas as pd

    frames = snapshots.split()
    states = [_state(text) for text in _STATES]
    # Check every snapshot and ALL other fragments, including unused stock.
    for i, (mol, frame) in enumerate(zip(states, frames, strict=True)):
        reductions, protonations = (i+1)//2, i//2
        stock = (["[Na+]"] * reductions + ["[Na]"] * (2-reductions)
                 + ["[NH2-]"] * protonations + ["N"] * (2-protonations))
        if Counter(_fragments(mol)) != Counter([Chem.CanonSmiles(frame), *stock]):
            raise ValueError(f"State {i} disagrees with the illustrated structure or stock.")
        if _inventory(mol) != _inventory(states[0]):
            raise ValueError(f"Unbalanced sodium reduction at state {i}.")

    rows = []
    # Width changes at every step; adjacent checks share the same mapped
    # intermediate object. Use the ordinary independent ledger at each width.
    for i, (before, after, (title, width, moves)) in enumerate(
            zip(states[:-1], states[1:], _MOVES, strict=True), 1):
        check, = _check_path([(title, before, moves, after)], (frames[i],), width)
        _, charge, electrons = _inventory(after)
        arrows = [(s, t[1] if width == 2 and isinstance(t, tuple) else t, bend)
                  for s, t, bend in moves]
        rows.append(dict(
            path=1, step=i, mechanism=name, rank="worked example", action=title,
            before=Chem.MolToSmiles(before), after=Chem.MolToSmiles(after),
            mapped_before=_mapped_state(before), mapped_after=_mapped_state(after),
            electron_layout=_layout(i-1), electron_layout_after=_layout(i),
            transfers=[(s, t) for s, t, _ in moves], drawing_arrows=arrows,
            arrow_guide="; ".join(f"{j}: {_point(s)} → {_point(t)}"
                                  for j, (s, t, _) in enumerate(moves, 1)),
            electrons_per_arrow=width, independent_electrons=check,
            charge=charge, electrons=electrons, verified=True))
    products = (Chem.CanonSmiles(frames[-1]),)
    return dict(steps=pd.DataFrame(rows), candidates=pd.DataFrame([dict(products=products)]),
                notes=["Each Na represents the source of one solvated electron in liquid ammonia. "
                       "The first three fishhooks together show one reduction in a localized "
                       "Lewis drawing. The E endpoint is the illustrated branch; intermediate "
                       "geometries, ion pairing and product ratios are not assigned."])
