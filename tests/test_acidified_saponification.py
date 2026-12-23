"""Complete aqueous ester cleavage followed by a separate, mapped acid workup."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._ester_hydrolysis import _path
from organic_chemistry_toolkit._independent_review import _verify


KEY = "NaOH/H2O then H3O+"


@pytest.mark.parametrize("start,conditions,products,count", [
    ("COC=O", KEY, ("O=CO", "CO"), 1),
    ("CCOC(=O)c1ccccc1", "KOH, H2O, reflux then H3O+", ("O=C(O)c1ccccc1", "CCO"), 1),
    ("O=C1OCCC1", "NaOH, H2O, heat then H+", ("OCCCC(=O)O",), 1),
    ("COC(=O)CCC(=O)OC", KEY, ("O=C(O)CCC(=O)O", "CO", "CO"), 2),
])
def test_complete_acidified_group(start, conditions, products, count):
    result = predict_reaction(start, conditions)
    assert result["reagent"] == KEY
    expected = tuple(sorted(map(Chem.CanonSmiles, products)))
    assert result["candidates"].products.tolist() == [expected]
    audit, = result["audit"]["independent"]
    assert audit["net_balance"] == audit["charge"] == audit["mechanism"] == "pass"
    steps = generate_mechanism(start, conditions, show=False)["steps"]
    assert len(steps) == 4 * count and steps.independent_electrons.eq("pass").all()
    salts = Chem.MolFromSmiles(steps.iloc[3 * count - 1].after)
    assert len(salts.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[O-]"))) == count
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(".".join(products + ("O",) * count))


def test_workup_hydrogen_and_alkoxy_identity():
    start = "CC(=O)[18O][C@H](C)CC"
    result = predict_reaction(start, KEY)
    row = result["candidates"].iloc[0]
    assert row.products == ("CC(=O)O", Chem.CanonSmiles("[18OH][C@H](C)CC"))
    audit, = result["audit"]["independent"]
    assert audit["isotopes"] == audit["stereo"] == "pass"
    steps = _path(Chem.MolFromSmiles(start), row)
    _, before, moves, after = steps[-1]
    acceptor, (_, hydrogen), _ = moves[0]
    donor = before.GetAtomWithIdx(hydrogen).GetNeighbors()[0]
    assert donor.GetFormalCharge() == 1 and donor.GetAtomicNum() == 8
    assert acceptor == steps[0][2][0][0]
    assert after.GetBondBetweenAtoms(acceptor, hydrogen) is not None
    assert after.GetBondBetweenAtoms(donor.GetIdx(), hydrogen) is None


@pytest.mark.parametrize("start", ["CC(=O)NC", "CC(=O)OC(C)(C)C", "COC(=O)CCCl", "CC(=O)OC.O"])
def test_withhold_unsupported_substrate(start):
    assert predict_reaction(start, KEY)["candidates"].empty


def test_aqueous_base_and_workup_boundaries():
    start = "CCOC(C)=O"
    assert predict_reaction(start, KEY, "MeOH")["candidates"].empty
    salt = ("CC(=O)[O-]", "CCO", "[Na+]")
    assert predict_reaction(start, "NaOH", "water")["candidates"].products.tolist() == [salt]
    assert predict_reaction(start, "NaOH/H2O (excess)")["candidates"].products.tolist() == [salt]
    assert predict_reaction(start, "NaOH then HCl")["reagent"] == "NaOH then HCl"


def test_missing_workup_water_fails_balance_and_replay():
    start = "COC(=O)CCC(=O)OC"
    mol = Chem.MolFromSmiles(start)
    result = predict_reaction(start, KEY)
    row = result["candidates"].iloc[0]
    row.changes["coproducts"] = ("O",)
    audit, = _verify(result, [mol])
    assert audit["net_balance"] == audit["mechanism"] == "fail"
    with pytest.raises(ValueError, match="water per ester"):
        _path(mol, row)


def test_wrong_charge_and_site_fail_independent_review_and_replay():
    start = "CC(=O)OCC"
    mol = Chem.MolFromSmiles(start)
    result = predict_reaction(start, KEY)
    row = result["candidates"].iloc[0]
    result["candidates"].at[0, "products"] = ("CC(=O)[O-]", "CCO")
    audit, = _verify(result, [mol])
    assert audit["charge"] == audit["net_balance"] == "fail"
    with pytest.raises(ValueError, match="product group"):
        _path(mol, result["candidates"].iloc[0])
    result["candidates"].at[0, "products"] = ("CC(=O)O", "CCO")
    row.changes["broken_bonds"] = [(3, 4)]
    assert _verify(result, [mol])[0]["mechanism"] == "fail"
    with pytest.raises(ValueError, match="every ester"):
        _path(mol, row)
