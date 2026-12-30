"""Mapped heavy-atom edits. A correspondence is evidence of origin, not a mechanism."""
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem import rdChemReactions


def _atoms(mol):
    atoms = {}
    for atom in mol.GetAtoms():
        tag = atom.GetAtomMapNum()
        if not tag or tag in atoms:
            raise ValueError("Every atom needs one distinct positive map number per side.")
        atoms[tag] = atom
    return atoms


def _bonds(mol):
    return {tuple(sorted((bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()))):
            bond.GetBondTypeAsDouble() for bond in mol.GetBonds()}


def _extract(before, after):
    """Extract an observed edit, omitting internal bonds of discarded fragments."""
    left, right = _atoms(before), _atoms(after)
    if not right or not right.keys() <= left.keys():
        raise ValueError("A product atom has no source.")
    changes = []
    for i in sorted(right):
        a, b = left[i], right[i]
        if (a.GetAtomicNum(), a.GetIsotope()) != (b.GetAtomicNum(), b.GetIsotope()):
            raise ValueError("Mapped element or isotope changed.")
        charge = b.GetFormalCharge() - a.GetFormalCharge()
        hydrogen = b.GetTotalNumHs() - a.GetTotalNumHs()
        if charge or hydrogen:
            changes.append((i, charge, hydrogen))
    old, new = _bonds(before), _bonds(after)
    edits = tuple((i, j, old.get((i, j), 0), new.get((i, j), 0))
                  for i, j in sorted(old.keys() | new.keys())
                  if (i in right or j in right) and old.get((i, j)) != new.get((i, j)))
    centers = {k for i, j, _, _ in edits for k in (i, j)} | {i for i, _, _ in changes}
    return dict(bonds=edits, charge_h=tuple(changes), centers=tuple(sorted(centers)),
                omitted=tuple(sorted(left.keys() - right.keys())))


def _step_edit(step):
    """Use the selected atom history, with one-based maps in concatenated input order."""
    if step["check"] != "exact_match":
        return None
    product = Chem.MolFromSmiles(step["forward_product"])
    inputs = [Chem.MolFromSmiles(s) for s in step["inputs"]]
    before = Chem.Mol()
    offsets = []
    for mol in inputs:
        offsets.append(before.GetNumAtoms())
        before = Chem.CombineMols(before, mol)
    for a in before.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    for mapping in step["atom_origin_options"]:
        if len(mapping) != product.GetNumAtoms() or not all(mapping):
            continue
        if any(mapping[i] != ref for i, ref in step["carbon_origins"].items()):
            continue
        for atom, (slot, i) in zip(product.GetAtoms(), mapping):
            if not (0 <= slot < len(inputs) and 0 <= i < inputs[slot].GetNumAtoms()):
                return None
            atom.SetAtomMapNum(offsets[slot] + i + 1)
        try:
            ledger = _extract(before, product)
        except ValueError:
            return None
        indices = {a.GetAtomMapNum(): a.GetIdx() for a in product.GetAtoms()}
        return dict(ledger, product_sites=tuple(sorted(indices[t] for t in ledger["centers"] if t in indices)),
                    input_sizes=tuple(m.GetNumAtoms() for m in inputs))
    return None


@lru_cache(maxsize=1)
def _join_rules():
    """Compile intact-arm joins from mapped rules, independent of inverse templates.

    Require one new inter-input adjacency and no other adjacency change
    among retained atoms. Bond orders may change (e.g. carbonyl addition).
    """
    from .registry import reaction_registry
    from ._enol_ether import _NAME

    rules = []
    for name, profile in reaction_registry.items():
        # These acyl substitutions are transient ketones; their dedicated
        # two-event planner is responsible for the second Grignard attack.
        if (name == _NAME or name.endswith("Grignard acyl substitution")
                or "." not in profile["smarts"].split(">>")[0]):
            continue
        rxn = rdChemReactions.ReactionFromSmarts(profile["smarts"])
        if rxn.GetNumReactantTemplates() != 2 or not rxn.GetNumProductTemplates():
            continue
        reactants = tuple(rxn.GetReactants())
        product = rxn.GetProductTemplate(0)
        try:
            kept = _atoms(product)
        except ValueError:
            continue
        tags = [(a.GetAtomMapNum(), (slot, a.GetIdx())) for slot, mol in enumerate(reactants)
                for a in mol.GetAtoms() if a.GetAtomMapNum()]
        source = dict(tags)
        if len(source) != len(tags) or not kept.keys() <= source.keys():
            continue
        old = {pair for mol in reactants for pair in _bonds(mol) if set(pair) <= kept.keys()}
        new = set(_bonds(product))
        if old - new or len(new - old) != 1:
            continue
        pair, = new - old
        ends = sorted(source[t] for t in pair)
        if ends[0][0] == ends[1][0]:
            continue
        arms = tuple((mol, ends[slot][1], tuple(a.GetIdx() for a in mol.GetAtoms()
                                                if a.GetAtomMapNum() not in kept))
                     for slot, mol in enumerate(reactants))
        rules.append((name, arms))
    return tuple(rules)
