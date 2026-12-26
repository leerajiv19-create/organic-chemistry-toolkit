"""Strict two-input provenance gate for Phase 4.1 planner candidates."""

from rdkit import Chem

from organic_chemistry_toolkit.route_planner import _step, reaction_outcomes


def _accounted(sources, product, origins, carbon):
    """Indices refer to the original input strings and forward SMILES order."""
    if not isinstance(carbon, dict) or len(origins) != product.GetNumAtoms():
        return False
    # Python considers True == 1 and 0.0 == 0; neither is an atom index.
    if any(type(i) is not int or not isinstance(ref, tuple)
           or any(type(n) is not int for n in ref) for i, ref in carbon.items()):
        return False
    used, contributors = set(), set()
    expected = {}
    for atom, ref in zip(product.GetAtoms(), origins):
        if not isinstance(ref, tuple) or len(ref) != 2 or ref in used:
            return False
        slot, index = ref
        if type(slot) is not int or slot not in (0, 1) or type(index) is not int:
            return False
        if not 0 <= index < sources[slot].GetNumAtoms():
            return False
        source = sources[slot].GetAtomWithIdx(index)
        if (source.GetAtomicNum() != atom.GetAtomicNum()
                or source.GetIsotope() != atom.GetIsotope()):
            return False
        used.add(ref)
        if atom.GetAtomicNum() > 1:
            contributors.add(slot)
        if atom.GetAtomicNum() == 6:
            expected[atom.GetIdx()] = ref
    return contributors == {0, 1} and carbon == expected


def verify(step, pair, target):
    """Require an exact ordered _step and unique origins for every explicit atom.

    Ordinary implicit hydrogen exchange is outside the trace. The target may
    be written in another atom order; never use its indices for the trace.
    """
    if not isinstance(step, dict) or not isinstance(pair, (list, tuple)) or len(pair) != 2:
        return False
    pair = tuple(pair)
    try:
        if step["inputs"] != pair or step["check"] != "exact_match" or step["stereo_scope"] != "exact":
            return False
        strings = (*pair, target, step["product"], step["forward_product"])
        if any(not isinstance(s, str) or not s or any(c.isspace() for c in s) for s in strings):
            return False
        mols = [Chem.MolFromSmiles(s) for s in strings]
        if any(not m or any(not a.GetAtomicNum() for a in m.GetAtoms()) for m in mols):
            return False
        if len({Chem.MolToSmiles(m, isomericSmiles=True) for m in mols[2:]}) != 1:
            return False

        reaction = step["reaction"]
        replay = _step(pair, reaction, step["product"], "Phase 4.1 origin verification")
        fields = ("inputs", "check", "stereo_scope", "forward_product", "carbon_origins",
                  "coproducts", "product_bond_edits", "new_cc_bonds", "bond_sites")
        if not replay or any(step[k] != replay[k] for k in fields):
            return False

        # _step projects the full lineage onto carbons. Recover the selected
        # row's heteroatom origins too, including carbon-free partners.
        result = reaction_outcomes(pair[0], reaction, pair[1], explain=True)
        for row in result["ranked_outcomes"]:
            products = row["products"]
            if step["forward_product"] not in products:
                continue
            i = products.index(step["forward_product"])
            if tuple(products[:i] + products[i + 1:]) != step["coproducts"]:
                continue
            changes = row["why"]["changes"]
            if not changes["available"]:
                return False
            return _accounted(mols[:2], mols[-1], changes["product_origins"][i],
                              step["carbon_origins"])
    except (AttributeError, IndexError, KeyError, OverflowError, RuntimeError, TypeError, ValueError):
        return False
    return False
