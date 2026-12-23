from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from organic_chemistry_toolkit import _chromic_oxidation as oxidation


@pytest.mark.parametrize("substrate, target, waters, carbon_dioxide", [
    ("CC(O)CC(O)CC", "CC(=O)CC(=O)CC", 2, 0),
    ("C[C@H](O)CC[C@@H](O)CC[C@H](C)CC", "CC(=O)CCC(=O)CC[C@H](C)CC", 2, 0),
    ("C[C@@H](O)CC[C@H](O)CC[C@@H](C)CC", "CC(=O)CCC(=O)CC[C@@H](C)CC", 2, 0),
    ("OC1CCC(O)CC1", "O=C1CCC(=O)CC1", 2, 0),
    ("CC(O)[C@](C)(CC)CCC(O)C", "CC(=O)[C@](C)(CC)CCC(=O)C", 2, 0),
    ("CC(O)CCC(O)CCC(O)C", "CC(=O)CCC(=O)CCC(=O)C", 3, 0),
    ("CCc1cccc(C)c1", "O=C(O)c1cccc(C(=O)O)c1", 3, 1),
    ("CC(C)c1ccccc1", "O=C(O)c1ccccc1", 3, 2),
    ("Cc1ccc(C(C)(C)C)cc1", "O=C(O)c1ccc(C(C)(C)C)cc1", 1, 0),
    ("Cc1ccc([C@](C)(CC)CCC)cc1", "O=C(O)c1ccc([C@](C)(CC)CCC)cc1", 1, 0),
])
def test_complete_oxidation(substrate, target, waters, carbon_dioxide):
    m = Chem.MolFromSmiles(substrate)
    for source in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        notes = []
        data, = oxidation._predict(source, "", None, notes)
        row = SimpleNamespace(**data)
        assert row.products == (Chem.CanonSmiles(target),)
        assert Chem.MolToSmiles(source) == Chem.CanonSmiles(substrate)
        assert "sufficient oxidant" in " ".join(notes)
        if "c" in substrate:
            assert "hot" in " ".join(notes)
        assert row.changes["coproducts"] == ("O",) * waters + ("O=C=O",) * carbon_dioxide
        before = Chem.MolFromSmiles(substrate + "." + row.changes["net_inputs"])
        after = Chem.MolFromSmiles(".".join(row.products + row.changes["coproducts"]))
        assert rdMolDescriptors.CalcMolFormula(before) == rdMolDescriptors.CalcMolFormula(after)
        expected, kind, note = oxidation._endpoint(source, row)
        assert expected is not None, note
        assert row.mechanism == kind and Chem.MolToSmiles(expected) == row.products[0]


@pytest.mark.parametrize("substrate", [
    "CC(O)C", "OCCCCO", "CC(O)CCO", "CC(O)C(O)C", "CC(O)CC(O)(C)C", "OC1CC(O)C1",
    "CC(O)CC(O)C=C", "CC(O)CC(O)C=O", "CC(O)C[C@H](C)C(O)C", "CC(O)CC(O)Cc1ccccc1",
    "CC(C)(C)c1ccccc1", "c1ccc2c(c1)CCC2", "c1ccc(CCc2ccccc2)cc1",
    "Cc1ccccc1O", "Cc1ccccc1N", "Cc1ccccc1.C", "[13CH3]c1ccccc1", "[CH2]c1ccccc1",
])
def test_ambiguous_or_incompatible_substrates(substrate):
    notes = []
    assert oxidation._predict(Chem.MolFromSmiles(substrate), "", None, notes) == []
    assert notes


def test_conditions_and_corrupted_site_or_ledger():
    m = Chem.MolFromSmiles("CCc1ccc(C)cc1")
    assert not oxidation._predict(m, "water", 25, [])
    assert not oxidation._predict(m, "ethanol", 80, [])
    data, = oxidation._predict(m, "aqueous", 80, [])
    row = SimpleNamespace(**data)
    row.sites = {1: (0, 0)}
    assert oxidation._endpoint(m, row)[0] is None
    row.sites = data["sites"]
    row.changes["coproducts"] = ("O",)
    assert oxidation._endpoint(m, row)[0] is None
