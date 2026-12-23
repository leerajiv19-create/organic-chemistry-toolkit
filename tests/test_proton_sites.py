from types import SimpleNamespace

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._proton_sites import (
    _ENOLATE,
    _PHENOL,
    _endpoint,
    _path,
    _predict,
)


@pytest.mark.parametrize("substrate,expected,competition", [
    ("Oc1ccccc1", "[O-]c1ccccc1", False),
    ("CC(=O)c1ccc(O)cc1", "CC(=O)c1ccc([O-])cc1", True),
    ("O=CCc1ccc(O)cc1", "O=CCc1ccc([O-])cc1", True),
    ("CC(=O)Cc1cc(O)ccc1CC=O", "CC(=O)Cc1cc([O-])ccc1CC=O", True),
    ("COc1cc(O)ccc1[C@H](O)C", "COc1cc([O-])ccc1[C@H](O)C", False),
])
def test_hydroxide(substrate, expected, competition):
    m = Chem.MolFromSmiles(substrate)
    raw, = _predict(m, _PHENOL, "water", 20, [])
    row = SimpleNamespace(**raw)
    assert ("enolization" in row.selectivity) == competition
    assert row.products == (Chem.CanonSmiles(expected),)
    result = kit.predict_reaction(substrate, "hydroxide ion")
    assert result["favored_groups"] == [row.products]
    assert Chem.MolToSmiles(_endpoint(m, row, _PHENOL)[0]) == row.products[0]
    step, = _path(m, row, _PHENOL)
    assert len(step[2]) == 2
    assert sorted(Chem.MolToSmiles(Chem.RemoveHs(step[3])).split(".")) == sorted([*row.products, "O"])


def test_gamma_cue_is_distinct_from_bare_base():
    s = "CC(=O)/C=C/C"
    r = kit.predict_reaction(s, "LDA")
    assert not r["favored_groups"]
    assert set(r["candidates"].products) == {("C=C([O-])/C=C/C",), ("C=CC=C(C)[O-]",)}
    assert kit.predict_reaction(s, "LDA (gamma)")["candidates"].products.tolist() == [("C=CC=C(C)[O-]",)]
    steps = kit.generate_mechanism(s, "LDA", show=False)["steps"]
    assert len(steps) == 2 and set(steps.independent_electrons) == {"pass"}


@pytest.mark.parametrize("substrate,expected", [
    ("CC(=O)C", "C=C([O-])C"),
    ("CCC(=O)CC", "CC=C([O-])CC"),
    ("CC(=O)C(C)(C)C", "C=C([O-])C(C)(C)C"),
    ("CC(=O)c1ccccc1", "C=C([O-])c1ccccc1"),
    ("C=CC(=O)C", "C=CC([O-])=C"),
    ("CC(=O)/C=C/C", "C=C([O-])/C=C/C"),
    ("C=CC(=O)[C@H](C)CC", "C=CC([O-])=C(C)CC"),
    ("C=CC(=O)C[C@H](C)CC", "C=CC([O-])=C[C@H](C)CC"),
])
def test_lda(substrate, expected):
    m = Chem.MolFromSmiles(substrate)
    raw, = [r for r in _predict(m, _ENOLATE, "thf", -78, []) if "gamma_site" not in r["changes"]]
    row = SimpleNamespace(**raw)
    assert row.products == (Chem.CanonSmiles(expected),)
    assert "resonance" in row.selectivity
    assert Chem.MolToSmiles(_endpoint(m, row, _ENOLATE)[0]) == row.products[0]
    step, = _path(m, row, _ENOLATE)
    assert len(step[2]) == 3
    assert sorted(Chem.MolToSmiles(Chem.RemoveHs(step[3])).split(".")) == sorted(
        [*row.products, "CC(C)NC(C)C"])


@pytest.mark.parametrize("key,substrate,medium", [
    (_PHENOL, "OCCc1ccccc1", ""),
    (_PHENOL, "Oc1ccc(O)cc1", ""),
    (_PHENOL, "Oc1ccccc1C(=O)O", ""),
    (_PHENOL, "Oc1ccccc1C(=O)CC(=O)C", ""),
    (_PHENOL, "Oc1ccccc1", "dryether"),
    (_ENOLATE, "CCC(=O)C", ""),
    (_ENOLATE, "C=CC(=O)C=C", ""),
    (_ENOLATE, "CC=O", ""),
    (_ENOLATE, "CC(=O)OC", ""),
    (_ENOLATE, "O=C1CCCCC1", ""),
    (_ENOLATE, "CC(=O)CC(=O)C", ""),
    (_ENOLATE, "CC(=O)c1ccc(O)cc1", ""),
    (_ENOLATE, "CC(=O)C", "water"),
    (_ENOLATE, "[2H]CC(=O)C", ""),
])
def test_abstain(key, substrate, medium):
    assert not _predict(Chem.MolFromSmiles(substrate), key, medium, None, [])


@pytest.mark.parametrize("change", [
    {"proton_site": 1}, {"coproducts": ("O",)}, {"charge_change": 0},
])
def test_detect_corrupt_ledger(change):
    m = Chem.MolFromSmiles("CC(=O)C")
    raw, = _predict(m, _ENOLATE, "", None, [])
    row = SimpleNamespace(**raw)
    row.changes.update(change)
    assert _endpoint(m, row, _ENOLATE)[0] is None
    with pytest.raises(ValueError):
        _path(m, row, _ENOLATE)
