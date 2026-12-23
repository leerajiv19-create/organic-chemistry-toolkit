"""Sequential Wittig chemistry: incoming salts, equivalent sites and stage order."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit import _ylide_transfer as wt


@pytest.mark.parametrize("start,product", [
    ("ICCCC", "CCC/C=C/CC"),
    ("BrCC(=O)CC", "CCC(=O)/C=C/CC"),
    ("COC(=O)CI", "COC(=O)/C=C/CC"),
    ("C[C@H](CC)CCBr", "C[C@H](CC)C/C=C/CC"),
])
def test_phosphonium_to_alkene(start, product):
    s = Chem.MolFromSmiles(start)
    aldehyde = Chem.MolFromSmiles("CCC=O")
    label = "triphenylphosphine then n-butyllithium then propanal"
    r = kit.predict_reaction(s, label)
    e, z = (Chem.CanonSmiles(p) for p in (product, product.replace("/CC", "\\CC")))
    assert {p for p, in r["candidates"].products} == {e, z}
    assert r["favored_groups"] == ([(e,)] if "=O" in start else [])
    assert all(v["net_balance"] == v["mechanism"] == v["stereo"] == "pass"
               for v in r["audit"]["independent"])
    flow = kit.generate_mechanism(s, label, show=False)["steps"]
    assert flow.independent_electrons.tolist() == ["pass"] * 8
    for _, group in flow.groupby("path"):
        assert group.mapped_after.tolist()[:-1] == group.mapped_before.tolist()[1:]
    row = next(r["candidates"].itertuples())
    assert wt._staged_endpoint(s, aldehyde, row._replace(changes={**row.changes, "coproducts": ()}))[0] is None
    assert wt._staged_endpoint(s, aldehyde, row._replace(products=(z if row.products == (e,) else e,)))[0] is None


@pytest.mark.parametrize("start", ["CCC(Br)C", "CC(C)(C)CBr", "BrCCO", "BrCCCBr", "BrCCC=O", "C=CCBr"])
def test_incompatible_precursors(start):
    assert kit.predict_reaction(start, "PPh3 then n-BuLi then butanal")["candidates"].empty


def test_separate_stages_and_conflicting_conditions():
    for label in ("PPh3, n-BuLi, propanal", "PPh3 then propanal then n-BuLi",
                  "PPh3 then n-BuLi then propanal, water"):
        with pytest.raises(ValueError):
            kit.predict_reaction("CCCCBr", label)
    label = "(i) PPh3 (ii) n-BuLi (iii) propanal"
    assert kit.predict_reaction("CCCCBr", label, "water")["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting"):
        kit.predict_reaction("CCCCBr", label, second="CC=O")
