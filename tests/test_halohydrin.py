import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("start,product", [
    ("C[C@H](O)[C@H](Br)CC", "CC[C@@H]1O[C@H]1C"),
    ("C[C@@H](O)[C@@H](Br)CC", "CC[C@H]1O[C@@H]1C"),
    ("OCCBr", "C1CO1"),
    ("CC(O)C(Br)C", "CC1OC1C"),
    ("O[C@H]1CCC[C@@H]1I", "C1C[C@@H]2O[C@@H]2C1"),
])
def test_carbonate_backside_closure(start, product):
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 5, randomSeed=81):
        result = kit.generate_mechanism(drawing, "sodium carbonate", show=False)
        assert result["candidates"].products.tolist() == [(Chem.CanonSmiles(product),)]
        steps = result["steps"]
        assert len(steps) == 2 and steps.charge.eq(-2).all() and steps.verified.all()
        assert steps.independent_electrons.eq("pass").all()
        assert "O=C([O-])O" in Chem.CanonSmiles(steps.after.iloc[-1])


@pytest.mark.parametrize("start", [
    "O[C@H]1CCC[C@H]1I", "OC1CCCC1Br", "CC(O)C(Br)(C)C", "OCCCBr", "OCCF",
    "OCC(Cl)Br", "OCCBr.CC", "OCC(Br)CO", "O=C(O)c1ccc(O)cc1",
])
def test_blocked_or_ambiguous_closure(start):
    assert kit.predict_reaction(start, "Na2CO3")["candidates"].empty


def test_competing_sites_and_incorrect_hand():
    result = kit.predict_reaction("BrCC(O)CCl", "Na2CO3")
    assert set(result["candidates"].products) == {("BrCC1CO1",), ("ClCC1CO1",)}
    assert not result["favored_groups"]
    start = "C[C@H](O)[C@H](Br)CC"
    report = kit.predict_reaction(start, "Na2CO3")
    report["candidates"].at[0, "products"] = ("CC[C@H]1O[C@H]1C",)
    audit, = _verify(report, [Chem.MolFromSmiles(start)])
    assert audit["net_balance"] == "pass" and audit["stereo"] == "fail"
