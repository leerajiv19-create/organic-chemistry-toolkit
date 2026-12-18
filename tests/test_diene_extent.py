"""Complete cyclic diene reactions, distinct from single-site template matches."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._diene_extent import _complete
from organic_chemistry_toolkit.planning import _syn_outcome_trace


@pytest.mark.parametrize("start,fragments", [
    ("C1=CC=CCC1", ["O=CC=O", "O=CCCC=O"]),
    ("C1=CCC=CC1", ["O=CCC=O", "O=CCC=O"]),
    ("CC1=CC=CCC1", ["O=CC=O", "CC(=O)CCC=O"]),
    ("C1=CC=C[C@H](C)CC1", ["O=CC=O", "O=C[C@H](C)CCC=O"]),
])
def test_cleavage_keeps_both_fragments_and_multiplicity(start, fragments):
    substrate = Chem.MolFromSmiles(start)
    products, = _complete(substrate, "reductive ozonolysis")
    assert sorted(map(Chem.MolToSmiles, products)) == sorted(map(Chem.CanonSmiles, fragments))
    trace = _syn_outcome_trace((substrate,), products)
    assert trace["available"] and not trace["omitted_atoms"]
    assert len(trace["broken_bonds"]) == 2 and len(trace["formed_bonds"]) == 4
    assert all(change["after"] == "double" for change in trace["formed_bonds"])


@pytest.mark.parametrize("start", ["C1=CC=CCC1", "C1CC=CC=C1", "C1=CCCC=C1"])
def test_two_syn_pairs_give_one_meso_tetrol_and_two_enantiomers(start):
    substrate = Chem.MolFromSmiles(start)
    groups = _complete(substrate, "dihydroxylation")
    # All OH on one face, or the second adjacent pair on the opposite face.
    assert len(groups) == 3
    assert {Chem.MolToSmiles(p) for p, in groups} == {
        "O[C@@H]1[C@H](O)[C@H](O)CC[C@@H]1O",
        "O[C@H]1[C@H](O)[C@H](O)CC[C@H]1O",
        "O[C@@H]1[C@@H](O)[C@@H](O)CC[C@@H]1O",
    }
    for group in groups:
        trace = _syn_outcome_trace((substrate,), group)
        assert trace["available"] and not trace["omitted_atoms"]
        assert len(trace["template_sites"]) == len(trace["new_atoms"]) == 4
        assert len(trace["changed_bonds"]) == 2 and len(trace["formed_bonds"]) == 4
    assert not any(a.HasProp("react_atom_idx") for a in substrate.GetAtoms())


def test_substituted_diene_preserves_origin_indices_and_existing_center():
    substrate = Chem.MolFromSmiles("C1=CC=C[C@H](C)CC1")
    groups = _complete(substrate, "dihydroxylation")
    assert len(groups) == 4
    for product, in groups:
        assert product.GetAtomWithIdx(4).GetChiralTag() == substrate.GetAtomWithIdx(4).GetChiralTag()
        carbons = [a for a in product.GetAtoms() if a.GetAtomicNum() == 6]
        assert [(a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx")) for a in carbons] == [
            (0, i) for i in range(substrate.GetNumAtoms())]
        assert all(not a.HasProp("react_atom_idx") for a in product.GetAtoms() if a.GetAtomicNum() == 8)


@pytest.mark.parametrize("start", [
    "C1=CCCCC1", "C1=C=CCCC1", "C1=CC=CC=CC1", "C=CC=C", "C1=CC=CCCCC1",
    "C=C1CCC=CC1", "C1=CC=CCO1", "C1=CC=CCC1.C", "C1=CC=CC2CC12",
])
def test_unsupported_extent_defers_to_original_template(start):
    substrate = Chem.MolFromSmiles(start)
    for name in ("reductive ozonolysis", "dihydroxylation"):
        assert _complete(substrate, name) == ()
