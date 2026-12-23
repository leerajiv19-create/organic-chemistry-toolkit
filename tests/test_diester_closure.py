"""Dieckmann net endpoint, substrate scope and ordered conditions."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _diester_closure as closure
from organic_chemistry_toolkit._independent_review import _inventory
from organic_chemistry_toolkit._reagent_interpreter import _ordered, _stages, _text

_ADIPATE = "CCOC(=O)CCCCC(=O)OCC"


def _resolve(label):
    return closure._resolve(Chem.MolFromSmiles(_ADIPATE), _stages(_ordered(_text(label))))


@pytest.mark.parametrize("label", [
    closure._KEY,
    "1) LDA 1.0 equivalent 2) H3O⁺ strong acid and heat",
    "one equivalent lithium diisopropylamide then aqueous acid, reflux",
    "1 equiv LDA in THF; H+/H2O, Δ",
    "LDA, 1 eq then hot aqueous HCl",
    "(i) LDA (1.00 eq.) (ii) H2SO4/H2O, heat",
])
def test_ordered_workup(label):
    assert _resolve(label) == closure._KEY


@pytest.mark.parametrize("label", [
    "LDA then H3O+, heat", "2 equiv LDA then H3O+, heat",
    "LDA 1.1 equiv then H3O+, heat", "1 eq LDA, excess LDA then H3O+, heat",
    "1 eq LDA in water then H3O+, heat", "1 eq LDA then H3O+",
    "1 eq LDA then H2SO4, heat", "1 eq LDA then H3O+, ice, heat",
    "1 eq LDA then H3O+, heat, NaOH", "1 eq LDA then MeI then H3O+, heat",
    "H3O+, heat then 1 eq LDA", "LDA (1 equiv), H3O+, heat",
])
def test_missing_or_conflicting_conditions(label):
    assert _resolve(label) is None


@pytest.mark.parametrize("source,ketone,alcohol", [
    (_ADIPATE, "O=C1CCCC1", "CCO"),
    ("COC(=O)CCCCCC(=O)OC", "O=C1CCCCC1", "CO"),
    ("CC(C)OC(=O)CCC(C)(C)CCC(=O)OC(C)C", "O=C1CCC(C)(C)CC1", "CC(C)O"),
    ("COC(=O)C[C@H](C)[C@@H](C)CC(=O)OC", "O=C1C[C@H](C)[C@@H](C)C1", "CO"),
    ("COC(=O)C[C@@H](C)[C@H](C)CC(=O)OC", "O=C1C[C@@H](C)[C@H](C)C1", "CO"),
    ("COC(=O)C[C@H](C)[C@H](C)CC(=O)OC", "O=C1C[C@H](C)[C@H](C)C1", "CO"),
    ("COC(=O)CC(C)C(C)CC(=O)OC", "O=C1CC(C)C(C)C1", "CO"),
])
def test_net_balance_and_stereo(source, ketone, alcohol):
    original = Chem.MolFromSmiles(source)
    for m in (original, Chem.RenumberAtoms(original, list(reversed(range(original.GetNumAtoms()))))):
        raw, = closure._predict(m, "drythf", -78, [])
        row = SimpleNamespace(**raw)
        assert row.products == (Chem.CanonSmiles(ketone), alcohol, alcohol)
        assert row.changes["coproducts"] == ("O=C=O",)
        expected, _, _ = closure._endpoint(m, row)
        assert Chem.MolToSmiles(expected) == Chem.CanonSmiles(".".join(row.products))
        inputs = [m, Chem.MolFromSmiles(row.changes["net_inputs"])]
        outputs = [Chem.MolFromSmiles(s) for s in row.products + row.changes["coproducts"]]
        assert _inventory(inputs) == _inventory(outputs)


@pytest.mark.parametrize("source", [
    "COC(=O)CCCC(=O)OC", "COC(=O)CCCCCCC(=O)OC", "COC(=O)CCCCC(=O)OCC",
    "COC(=O)CC(C)CCC(=O)OC", "COC(=O)C(C)CCC(C)C(=O)OC", "COC(=O)CC=CCC(=O)OC",
    "COC(=O)CC(O)C(O)CC(=O)OC", "CCC(=O)OCCOC(=O)CC", _ADIPATE + ".CCO",
    "COC(=O)C[C@H](C)C(C)CC(=O)OC", "COC(=O)[13CH2]CCCC(=O)OC",
])
def test_outside_scope(source):
    m = Chem.MolFromSmiles(source)
    assert m is not None
    assert closure._resolve(m, _stages(closure._KEY.lower())) is None
    assert not closure._predict(m, "", None, [])


def test_conflicting_first_stage_and_tampered_endpoint():
    m = Chem.MolFromSmiles(_ADIPATE)
    assert not closure._predict(m, "meoh", None, [])
    assert not closure._predict(m, "thf", 80, [])
    raw, = closure._predict(m, "", None, [])
    for change in ({"coproducts": ("CCO", "O=C=O")}, {"net_inputs": "O.O"},
                   {"formed_bonds": [(0, 1)]}):
        row = SimpleNamespace(**{**raw, "changes": {**raw["changes"], **change}})
        assert closure._endpoint(m, row)[0] is None
    row = SimpleNamespace(**{**raw, "products": ("CC(=O)C1CC1",)})
    assert closure._endpoint(m, row)[0] is None
