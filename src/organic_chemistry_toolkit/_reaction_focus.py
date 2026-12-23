"""Gold teaching overlays. Keep all drawing metadata off the chemistry ledger."""
from rdkit import Chem

_GOLD = (1.0, .86, .40)
_MARK = "_octk_reaction_focus"


def _mark(mol, atoms, bonds):
    for i in atoms:
        mol.GetAtomWithIdx(i).SetBoolProp(_MARK, True)
    for a, b in bonds:
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond is None:
            raise ValueError(f"Missing highlighted bond {a}–{b}")
        bond.SetBoolProp(_MARK, True)


def _draw(drawer, mol, legend=""):
    atoms = [a.GetIdx() for a in mol.GetAtoms() if a.HasProp(_MARK)]
    bonds = [b.GetIdx() for b in mol.GetBonds() if b.HasProp(_MARK)]
    if not atoms and not bonds:
        drawer.DrawMolecule(mol, legend=legend)
        return
    drawer.DrawMolecule(mol, legend=legend, highlightAtoms=atoms, highlightBonds=bonds,
                        highlightAtomColors=dict.fromkeys(atoms, _GOLD),
                        highlightBondColors=dict.fromkeys(bonds, _GOLD))


def _step_focus(mol, transfers, after):
    """Follow electron sources before a step and destinations afterwards."""
    atoms, bonds = set(), set()
    for source, target in transfers:
        point = target if after else source
        if isinstance(point, tuple):
            bonds.add(point)
            atoms.update(point)
        else:
            atoms.add(point)
    _mark(mol, atoms, bonds)


def _bond_orders(mol):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): b.GetBondType()
            for b in mol.GetBonds()}


def _project(mol, state, atoms, bonds):
    """Match each visible component by identity, never by SMILES traversal order."""
    for a in state.GetAtoms():
        a.SetIntProp("_ledger_index", a.GetIdx())
    fragments = Chem.GetMolFrags(Chem.RemoveHs(state), asMols=True)
    indices = []
    parts = Chem.GetMolFrags(mol, asMols=True, fragsMolAtomMapping=indices)
    for part, ids in zip(parts, indices, strict=True):
        key = Chem.MolToSmiles(part)
        for fragment in fragments:
            if Chem.MolToSmiles(fragment) != key:
                continue
            match = fragment.GetSubstructMatch(part, useChirality=True)
            if not match:
                continue
            mapping = {fragment.GetAtomWithIdx(j).GetIntProp("_ledger_index"): i
                       for i, j in zip(ids, match, strict=True)}
            if atoms.isdisjoint(mapping):
                continue
            _mark(mol, [mapping[i] for i in atoms.intersection(mapping)],
                  [(mapping[a], mapping[b]) for a, b in bonds if a in mapping and b in mapping])
            break


def _net_focus(molecules, path):
    """Ignore sites that are restored by workup, including catalytic transfers."""
    from ._arrow_editor import _ledger_mol

    states = (_ledger_mol(path.iloc[0].mapped_before), _ledger_mol(path.iloc[-1].mapped_after))
    left, right = map(_bond_orders, states)
    changed = {pair for pair in left.keys() | right.keys() if left.get(pair) != right.get(pair)}
    atoms = {i for pair in changed for i in pair}
    for a, b in zip(states[0].GetAtoms(), states[1].GetAtoms(), strict=True):
        if a.GetFormalCharge() != b.GetFormalCharge():
            atoms.add(a.GetIdx())
    for mol, state, bonds in zip(molecules, states, (left, right), strict=True):
        _project(mol, state, atoms, changed.intersection(bonds))
