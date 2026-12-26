"""One-electron fragmentation of already formed molecular radical cations."""
from collections import Counter

from rdkit import Chem


# Use one localized drawing of each molecular ion. The neutral molecule
# and ejected electron belong to the preceding open-system ionization.
_IONS = {
    "8–25": "CCC[C+]1[CH]C=CC=C1",
    "33–34": "CC[Br+]",
    "35–36": "CC[O+]C",
    "37": "CC[OH+]",
    "38–39": "CC(=[O+])C",
    "40–41": "CC(=[O+])CCC",
}
_LABEL = "EI: fragment M⁺•"


def _expose_h(ion, site):
    expanded = Chem.AddHs(ion, onlyOnAtoms=[site])
    # Keep only the transferred hydrogen explicit.
    out = Chem.RWMol(expanded)
    for i in reversed(range(ion.GetNumAtoms()+1, expanded.GetNumAtoms())):
        out.RemoveAtom(i)
    Chem.SanitizeMol(out)
    return out.GetMol()


def _fragment(ion, moves):
    """Convert paired half-bond changes and nonbonding electrons to a Lewis graph."""
    delta = Counter()
    for source, sink, _ in moves:
        for point, n in ((source, -1), (sink, 1)):
            delta[tuple(sorted(point)) if isinstance(point, tuple) else point] += n
    out = Chem.RWMol(ion)
    shared = Counter()
    kinds = [None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE]
    for pair, change in delta.items():
        if not isinstance(pair, tuple):
            continue
        if abs(change) != 2:
            raise ValueError("Both electrons of each changed bond must be accounted for.")
        bond = ion.GetBondBetweenAtoms(*pair)
        order = int(bond.GetBondTypeAsDouble()) if bond else 0
        new = order + change // 2
        if not 0 <= new <= 3:
            raise ValueError("Impossible bond order in fragmentation.")
        if not new:
            out.RemoveBond(*pair)
        elif not order:
            out.AddBond(*pair, kinds[new])
        else:
            out.GetBondBetweenAtoms(*pair).SetBondType(kinds[new])
        for i in pair:
            shared[i] += new - order
    for atom in out.GetAtoms():
        i = atom.GetIdx()
        atom.SetFormalCharge(atom.GetFormalCharge() - delta[i] - shared[i])
        atom.SetNumRadicalElectrons((atom.GetNumRadicalElectrons() + delta[i]) % 2)
    # Keep localized bond orders for the electron check. Aromatic
    # perception would turn the restored ring into six 1.5-order bonds.
    Chem.SanitizeMol(out, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^
                     Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
    if Chem.GetFormalCharge(out) != 1 or sum(a.GetNumRadicalElectrons() for a in out.GetAtoms()) != 1:
        raise ValueError("Expected one positive charge and one unpaired electron.")
    return out.GetMol()


def _report(source, name, expected):
    import pandas as pd
    from .electron_flow import _check_path, _inventory, _mapped_state, _point

    ion = Chem.MolFromSmiles(source)
    layout = None
    if source == _IONS["8–25"]:
        title = "Benzylic cleavage restores the ring π pair and releases an ethyl radical"
        moves = [((1, 2), 1, .38), ((1, 2), (3, 4), -.38), (4, (3, 4), .4)]
    elif source == _IONS["33–34"]:
        title = "Both C–Br electrons go to bromine; neutral Br radical separates"
        moves = [((1, 2), 2, .4), ((1, 2), 2, -.4)]
    elif source in (_IONS["35–36"], _IONS["38–39"]):
        title = "α Cleavage: one C–C electron pairs with the O radical; methyl takes the other"
        moves = [((0, 1), 0, .4), ((0, 1), (1, 2), -.4), (2, (1, 2), .4)]
    elif source == _IONS["37"]:
        title = "Transfer β-H and cleave C–O; show the alkene radical cation in localized form"
        ion = _expose_h(ion, 0)
        layout = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
        moves = [(2, (2, 3), .4), ((0, 3), (2, 3), -.4), ((0, 3), 0, .4),
                 ((1, 2), 2, .4), ((1, 2), 2, -.4)]
    elif source == _IONS["40–41"]:
        title = "McLafferty rearrangement: transfer γ-H through a six-membered arrangement"
        ion = _expose_h(ion, 5)
        layout = [(-3, 1.7), (-1.5, .85), (-1.5, -.85), (0, 1.7),
                  (1.5, .85), (1.5, -.85), (0, -1.7)]
        moves = [(2, (2, 6), .4), ((5, 6), (2, 6), -.4), ((5, 6), (4, 5), .4),
                 ((3, 4), (4, 5), -.4), ((3, 4), (1, 3), .4), ((1, 2), (1, 3), -.4),
                 ((1, 2), 2, .4)]
    else:
        raise ValueError("Unregistered molecular ion.")
    after = _fragment(ion, moves)
    products = tuple(map(Chem.CanonSmiles, expected.split(".")))
    check, = _check_path([(title, ion, moves, after)], products, 1)
    _, charge, electrons = _inventory(after)
    row = dict(path=1, step=1, mechanism=name, rank="worked example", action=title,
               before=Chem.MolToSmiles(ion), after=Chem.MolToSmiles(after),
               mapped_before=_mapped_state(ion), mapped_after=_mapped_state(after),
               transfers=[(s, t) for s, t, _ in moves], drawing_arrows=moves,
               arrow_guide="; ".join(f"{i}: {_point(s)} → {_point(t)}"
                                     for i, (s, t, _) in enumerate(moves, 1)),
               electron_layout=layout, electrons_per_arrow=1, independent_electrons=check, charge=charge,
               electrons=electrons, verified=True)
    return dict(steps=pd.DataFrame([row]), candidates=pd.DataFrame([dict(products=products)]),
                notes=["Starts after electron ionization. Each fishhook moves one electron. "
                       "Localized radical and charge positions are bookkeeping drawings. "
                       "Only charged fragments are detected; intensities are not predicted."])
