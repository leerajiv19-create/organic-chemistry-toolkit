from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _diol_migration as pinacol
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory


def _checked(m):
    original = Chem.MolToSmiles(m)
    rows = {}
    for data in pinacol._predict(m, "water", 60, []):
        row = SimpleNamespace(**data)
        product, = row.products
        assert product not in rows
        rows[product] = row
        expected, mechanism, note = pinacol._endpoint(m, row)
        assert expected is not None, note
        assert Chem.MolToSmiles(expected) == product and mechanism == row.mechanism
        assert row.changes["net_inputs"] == "[OH3+]"
        assert row.changes["coproducts"] == ("O", "[OH3+]")
        assert _inventory([m]) == _inventory([expected, Chem.MolFromSmiles("O")])
        steps = pinacol._path(m, row)
        for _, before, moves, after in steps:
            assert _electron_check(before, moves, after) == "pass"
            assert _electron_check(before, moves[:-1], after) == "fail"
            assert Chem.GetFormalCharge(after) == 1
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")) == sorted(
            [product, "O", "[OH3+]"])
    assert Chem.MolToSmiles(m) == original
    return rows


@pytest.mark.parametrize("substrate, targets", [
    ("CC(O)(C)C(O)(C)C", ["CC(=O)C(C)(C)C"]),
    ("OCCO", ["CC=O"]),
    ("OCC(O)c1ccccc1", ["O=CCc1ccccc1"]),
    ("CC(O)C(O)C", ["CCC(=O)C", "CC(C)C=O"]),
    ("CC(O)C(O)(C)C", ["CC(=O)C(C)C", "CC(C)(C)C=O"]),
    ("OC1CCCCC1O", ["O=C1CCCCC1", "O=CC1CCCC1"]),
    ("OC1(CCCC1)C(C)(C)O", ["CC(=O)C1(C)CCCC1", "CC1(C)CCCCC1=O"]),
    ("OC1(CCC1)CO", ["O=CC1CCC1", "O=C1CCCC1"]),
    ("OC1(CC1)CO", ["O=C1CCC1"]),
    ("OC1(CCCCC1)C1(O)CCCCC1", ["O=C1CCCCCC12CCCCC2"]),
    ("OCC(O)CC[C@H](C)CC", ["O=CCCC[C@H](C)CC"]),
    ("OCC(O)CC[C@@H](C)CC", ["O=CCCC[C@@H](C)CC"]),
])
def test_carbonyls_and_balanced_paths(substrate, targets):
    m = Chem.MolFromSmiles(substrate)
    for source in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        assert set(_checked(source)) == {Chem.CanonSmiles(t) for t in targets}


@pytest.mark.parametrize("substrate, preferred, alternative, reason", [
    ("CC(O)C(O)C", "CCC(=O)C", "CC(C)C=O", "hydride"),
    # Benzylic ionization leaves only methyl available at the donor.
    ("CC(O)(C)C(O)(C)c1ccccc1", "CC(=O)C(C)(C)c1ccccc1",
     "CC(C)(C)C(=O)c1ccccc1", "benzylic"),
    # Equivalent ionizations allow a direct aryl vs methyl comparison.
    ("CC(O)(c1ccccc1)C(O)(C)c1ccccc1", "CC(=O)C(C)(c1ccccc1)c1ccccc1",
     "CC(C)(C(=O)c1ccccc1)c1ccccc1", "aryl"),
    ("OC1(CCC1)C(C)(O)c1ccccc1", "O=C1CCCC1(C)c1ccccc1",
     "CC(=O)C1(c2ccccc2)CCC1", "ring expansion"),
])
def test_distinguish_ionization_from_migration(substrate, preferred, alternative, reason):
    m = Chem.MolFromSmiles(substrate)
    for source in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        rows = _checked(source)
        assert Chem.CanonSmiles(alternative) in rows
        top = [r for r in rows.values() if r.priority]
        assert len(top) == 1 and top[0].products == (Chem.CanonSmiles(preferred),)
        assert reason in top[0].selectivity


@pytest.mark.parametrize("substrate", [
    "CC(O)(C)C(O)c1ccccc1",  # secondary benzylic vs tertiary aliphatic
    "OC1CCCCC1O", "OC1(CCC1)CO", "OC1(CCCC1)C(O)(C)C",
])
def test_unresolved_competition(substrate):
    rows = _checked(Chem.MolFromSmiles(substrate))
    assert len(rows) > 1 and not any(r.priority for r in rows.values())


def test_assisted_expansion_has_no_free_primary_cation():
    m = Chem.MolFromSmiles("OC1(CCC1)CO")
    row = _checked(m)["O=C1CCCC1"]
    steps = pinacol._path(m, row)
    assert len(steps[1][2]) == 3
    assert all(not a.GetFormalCharge() for _, _, _, state in steps
               for a in state.GetAtoms() if a.GetAtomicNum() == 6)


@pytest.mark.parametrize("substrate", [
    "CC(O)CCO", "CC(O)C(O)CO", "OC1CCC1O", "C=C(O)C(O)C", "CC(O)C(O)C=O",
    "NCC(O)C(O)C", "C[C@H](O)C(O)C", "O[C@H]1CCCC[C@@H]1O", "CC(O)C(O)[C@H](C)CC",
    "OCCO.O", "[2H]C(O)C(O)C", "CC([O-])C(O)C", "OC12CCCC1C(O)CC2",
])
def test_scope_and_unresolved_local_stereo(substrate):
    notes = []
    assert pinacol._predict(Chem.MolFromSmiles(substrate), "", None, notes) == []
    assert notes


def test_conditions_and_invalid_replay():
    m = Chem.MolFromSmiles("CC(O)C(O)C")
    assert not pinacol._predict(m, "ethanol", None, [])
    assert not pinacol._predict(m, "water", -78, [])
    row = _checked(m)["CCC(C)=O"]
    row.products = ("CC(C)C=O",)
    with pytest.raises(ValueError, match="endpoint"):
        pinacol._path(m, row)
    row.changes["coproducts"] = ("O",)
    assert pinacol._endpoint(m, row)[0] is None
    row.changes["coproducts"] = ("O", "[OH3+]")
    row.changes["diol_migration"] = (0, 1, 2, 3, 4)
    assert pinacol._endpoint(m, row)[0] is None
