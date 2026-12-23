from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _acid_endpoints as acid
from organic_chemistry_toolkit._independent_review import _inventory


def _check(source, key, targets, extras):
    before = Chem.MolToSmiles(source)
    notes = []
    medium = "toluene" if key == acid._LACTONE else "aqueous"
    data, = acid._predict(source, key, medium, 90, notes)
    row = SimpleNamespace(**data)
    assert Chem.MolToSmiles(source) == before
    assert row.products == tuple(map(Chem.CanonSmiles, targets))
    assert row.changes["coproducts"] == tuple(map(Chem.CanonSmiles, extras))
    graph, kind, note = acid._endpoint(source, row, key)
    assert graph is not None, note
    assert kind == row.mechanism
    assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(".".join(targets))
    inputs = [source, Chem.MolFromSmiles(row.changes["net_inputs"])]
    outputs = [Chem.MolFromSmiles(s) for s in row.products + row.changes["coproducts"]]
    assert _inventory(inputs) == _inventory(outputs)
    return row, " ".join(notes)


@pytest.mark.parametrize("substrate, target, size", [
    ("OCCCC(=O)O", "O=C1CCCO1", 5),
    ("C[C@H](O)CCC(=O)O", "C[C@H]1CCC(=O)O1", 5),
    ("C[C@@H](O)CCC(=O)O", "C[C@@H]1CCC(=O)O1", 5),
    ("O=C(O)CCCCO", "O=C1CCCCO1", 6),
    ("C[C@H](O)C[C@@H](C)CC(=O)O", "C[C@H]1C[C@@H](C)CC(=O)O1", 6),
    ("OCc1ccccc1C(=O)O", "O=C1OCc2ccccc21", 5),
    ("CC[C@H](C)CC(O)CCC(=O)O", "CC[C@H](C)CC1CCC(=O)O1", 5),
])
def test_ring_closure_and_retained_configuration(substrate, target, size):
    m = Chem.MolFromSmiles(substrate)
    for source in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        row, notes = _check(source, acid._LACTONE, (target,), ("O",))
        assert row.changes["ring_size"] == size
        assert "reversible" in notes and "water removal" in notes


@pytest.mark.parametrize("substrate, target, alcohol", [
    ("CCOC(=O)CC(=O)C", "CC(=O)C", "CCO"),
    ("COC(=O)C(C)C(=O)CC", "CCC(=O)CC", "CO"),
    ("CCCOC(=O)C(C)C(=O)c1ccccc1", "CCC(=O)c1ccccc1", "CCCO"),
    ("CC[C@@H](C)OC(=O)CC(C)=O", "CC(=O)C", "CC[C@@H](C)O"),
    ("CCOC(=O)C1CCCC1=O", "O=C1CCCC1", "CCO"),
    ("CCOC(=O)C1(C)CCCCC1=O", "CC1CCCCC1=O", "CCO"),
    ("CCOC(=O)C1CC[C@@H](C)CC1=O", "C1CC[C@@H](C)CC1=O", "CCO"),
    ("CCOC(=O)C1CC[C@H](C)CC1=O", "C1CC[C@H](C)CC1=O", "CCO"),
    ("CC(=O)[C@](CC)(C)C(=O)OC", "CC(=O)C(C)CC", "CO"),
    ("CC(=O)[C@@](CC)(C)C(=O)OC", "CC(=O)C(C)CC", "CO"),
    ("CC[C@H](C)C(=O)CC(=O)OC", "CCC(C)C(=O)C", "CO"),
    ("CC[C@H](C)CC(=O)CC(=O)OC", "CC[C@H](C)CC(=O)C", "CO"),
])
def test_coformed_ketone_and_alcohol(substrate, target, alcohol):
    m = Chem.MolFromSmiles(substrate)
    for source in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        row, notes = _check(source, acid._KETO, (target, alcohol), ("O=C=O",))
        assert row.changes["net_inputs"] == "O"
        assert Chem.CanonSmiles(alcohol) in notes and "CO2" in notes


@pytest.mark.parametrize("key, substrate", [
    (acid._LACTONE, "OCCC(=O)O"), (acid._LACTONE, "OCCCCCC(=O)O"),
    (acid._LACTONE, "OCCCC(=O)OC"), (acid._LACTONE, "OCC(O)CC(=O)O"),
    (acid._LACTONE, "OC1CCC1C(=O)O"), (acid._LACTONE, "CC(O)(C)CCC(=O)O"),
    (acid._LACTONE, "OCCC=C(C)C(=O)O"), (acid._LACTONE, "OCCCC(=O)[O-]"),
    (acid._KETO, "CCOC(=O)CCC(C)=O"), (acid._KETO, "CCOC(=O)CC(=O)OCC"),
    (acid._KETO, "O=C1OCCC(=O)C1"), (acid._KETO, "CC(C)(C)OC(=O)CC(C)=O"),
    (acid._KETO, "COC(=O)CC=O"), (acid._KETO, "COC(=O)CC(=O)C=C"),
    (acid._KETO, "COC(=O)CC(=O)CO"), (acid._KETO, "COC(=O)CC(=O)C.O"),
    (acid._KETO, "[13CH3]OC(=O)CC(C)=O"), (acid._KETO, "COC(=O)C1CC1=O"),
])
def test_competing_handles_and_wrong_topology(key, substrate):
    notes = []
    assert acid._predict(Chem.MolFromSmiles(substrate), key, "", None, notes) == []
    assert notes


@pytest.mark.parametrize("key, substrate, medium, temp", [
    (acid._LACTONE, "OCCCC(=O)O", "water", 90),
    (acid._LACTONE, "OCCCC(=O)O", "ethanol", None),
    (acid._KETO, "CCOC(=O)CC(=O)C", "water", 25),
    (acid._KETO, "CCOC(=O)CC(=O)C", "toluene", 90),
])
def test_conditions_and_corrupted_inventory(key, substrate, medium, temp):
    m = Chem.MolFromSmiles(substrate)
    assert acid._predict(m, key, medium, temp, []) == []
    data, = acid._predict(m, key, "", None, [])
    row = SimpleNamespace(**data)
    row.sites = {1: (0, 0)}
    assert acid._endpoint(m, row, key)[0] is None
    row.sites = data["sites"]
    row.changes["coproducts"] = ()
    assert acid._endpoint(m, row, key)[0] is None
