"""Independent endpoints, inventory, charge and steps for the iodoform reaction."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import (
    generate_mechanism,
    predict_reaction,
    reaction_outcomes,
)
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("ketone,acid", [
    ("CC(=O)c1ccccc1", "O=C(O)c1ccccc1"),
    ("CC(C)=O", "CC(=O)O"),
    ("CCC(=O)C", "CCC(=O)O"),
    ("CC[C@@H](C)CCC(=O)C", "CC[C@@H](C)CCC(=O)O"),
])
@pytest.mark.parametrize("workup", [False, True])
def test_methyl_ketone_endpoint(ketone, acid, workup):
    key = "I2/NaOH then H3O+" if workup else "I2/NaOH"
    product = Chem.CanonSmiles(acid if workup else acid.replace("(O)", "([O-])").replace(")O", ")[O-]"))
    report = predict_reaction(ketone, key, solvent="water")
    assert report["candidates"].products.tolist() == [(product,)]
    audit, = report["audit"]["independent"]
    assert audit["net_balance"] == audit["mechanism"] == audit["charge"] == "pass"
    steps = generate_mechanism(ketone, key, show=False)["steps"]
    assert len(steps) == 9 + workup and steps.independent_electrons.eq("pass").all()
    expected = product + ".IC(I)I" + ".[I-]" * 3 + ".O" * (3 + workup)
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(expected)


def test_haloform_rejects_false_workup_and_preserves_named_template():
    s = "CC(=O)c1ccccc1"
    report = predict_reaction(s, "I2/NaOH")
    report["candidates"].at[0, "products"] = ("O=C(O)c1ccccc1",)
    audit, = _verify(report, [Chem.MolFromSmiles(s)])
    assert audit["charge"] == audit["net_balance"] == "fail"
    assert reaction_outcomes(s, "haloform cleavage")["outcomes"] == [("IC(I)I", "O=C(O)c1ccccc1")]


@pytest.mark.parametrize("start", ["CCC(=O)CC", "CC(=O)OC", "CC=O", "CC(=O)CC(C)=O",
                                   "CC(=O)C=C", "CC(=O)[C@H](C)CC", "CC(=O)CC.O"])
def test_withhold_outside_simple_ketones(start):
    assert predict_reaction(start, "I2/NaOH")["candidates"].empty


def test_competing_alpha_site_and_tampered_inventory():
    m = Chem.MolFromSmiles("CCC(=O)C")
    for start in Chem.MolToRandomSmilesVect(m, 6, randomSeed=80):
        report = predict_reaction(start, "I2/NaOH")
        assert report["candidates"].products.tolist() == [("CCC(=O)[O-]",)]
        assert any("compete" in note for note in report["notes"])
    row = report["candidates"].iloc[0]
    row.changes["coproducts"] = ("CI",)
    audit, = _verify(report, [Chem.MolFromSmiles(start)])
    assert audit["net_balance"] == audit["mechanism"] == "fail"
    report = predict_reaction("CCC(=O)C", "I2/NaOH")
    row = report["candidates"].iloc[0]
    row.sites[3] = (0, 1)
    row.changes["haloform"] = (2, 3, 1)
    assert _verify(report, [m])[0]["mechanism"] == "fail"
