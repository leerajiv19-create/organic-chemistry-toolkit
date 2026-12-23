"""Independent controls for reagent order, reaction sites and substitution inventories."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("partner", ["N", "CNC", "N[C@@H](C)CC", "OCC"])
def test_scavenger_is_required_for_acyl_chloride(partner):
    source = "O=C(Cl)c1ccccc1"
    result = predict_reaction(source, "acyl chloride + nucleophile", second=partner)
    audit, = result["audit"]["independent"]
    assert audit["mechanism"] == audit["net_balance"] == "pass"
    row = result["candidates"].iloc[0]
    row.changes["coproducts"] = ("[Cl-]",)
    audit, = _verify(result, list(map(Chem.MolFromSmiles, [source, partner])))
    assert audit["mechanism"] == audit["net_balance"] == "fail"


def test_ammonia_supplies_two_nitrogens():
    label = "ammonia in excess"
    result = generate_mechanism("CC(=O)Cl", label, show=False)
    assert result["steps"].independent_electrons.tolist() == ["pass"] * 3
    assert Chem.CanonSmiles(result["steps"].iloc[-1].after) == Chem.CanonSmiles("CC(N)=O.[NH4+].[Cl-]")
    # Aqueous aminolysis is a candidate; excess alone does not establish
    # concentration or justify ranking it over competing hydrolysis.
    for reagent, solvent in ((label, "water"), ("excess NH3(aq)", "")):
        wet = predict_reaction("CC(=O)Cl", reagent, solvent=solvent)
        assert wet["candidates"].products.tolist() == [("CC(N)=O",)]
        assert not wet["favored_groups"] and not wet["minor_groups"]
        assert wet["audit"]["independent"][0]["net_balance"] == "pass"
        assert any("hydrolysis" in note and "concentration" in note for note in wet["notes"])
    assert predict_reaction("CC(=O)Cl", "ethylamine", solvent="water")["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting second partner"):
        predict_reaction("CC(=O)Cl", label, second="CN")


def test_ordered_aqueous_base_and_acid():
    label = "Heat with aqueous potassium hydroxide, then acidify with hydrochloric acid"
    assert predict_reaction("COC(=O)CC", label)["candidates"].products.tolist() == [("CCC(=O)O", "CO")]
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("COC(=O)CC", label, temperature=0)
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("COC(=O)CC", label, solvent="ethanol")


def test_zinc_workup_is_not_peroxide():
    result = predict_reaction("CCC=CCC", "ozone then zinc and water")
    assert result["candidates"].products.tolist() == [("CCC=O", "CCC=O")]
    assert any("zinc byproducts" in text for text in result["notes"])
    assert predict_reaction("CCC=CCC", "ozone then hydrogen peroxide")["candidates"].products.tolist() == [
        ("CCC(=O)O", "CCC(=O)O")]


@pytest.mark.parametrize("label", [
    "Zn/H2O then ozone", "ozone then Zn/H2O + H2O2", "hydrogen gas over palladium(II) on carbon",
    "excess NH3 + additive", "heat with aqueous NaOH, H3O+", "NaI in dry acetone + NaCN",
])
def test_extra_roles_or_wrong_order(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CC(=O)Cl", label)


def test_exchange_and_hot_elimination():
    label = "sodium iodide in anhydrous acetone"
    assert predict_reaction("CCCCCl", label)["candidates"].products.tolist() == [("CCCCI",)]
    assert predict_reaction("CC(C)(C)CCl", label)["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCCCCl", label, solvent="water")
    hot = predict_reaction("CCC(C)(C)Br", "potassium hydroxide in ethanol under reflux")
    assert hot["favored_groups"] == [("CC=C(C)C",)]
    assert ("C=C(C)CC",) in hot["candidates"].products.tolist()


@pytest.mark.parametrize("key", ["Br2/FeBr3", "Cl2/FeCl3", "I2/oxidant"])
def test_aromatic_substitution_site_is_not_just_an_inventory(key):
    source = "C[C@H](O)c1ccccc1"
    result = predict_reaction(source, key)
    review = result["audit"]["independent"]
    assert len(review) == 3 and all(r["mechanism"] == r["stereo"] == "pass" for r in review)
    rows = result["candidates"]
    rows.at[0, "sites"] = rows.iloc[1].sites
    assert _verify(result, [Chem.MolFromSmiles(source)])[0]["mechanism"] == "fail"
