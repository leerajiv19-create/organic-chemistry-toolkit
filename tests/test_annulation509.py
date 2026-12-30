import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _annulation509 as a


@pytest.mark.parametrize("name,arm", tuple(zip(a._STEPS, ("C", "CC"))))
@pytest.mark.parametrize("ring", ["c2ccccc2", "c2ncncc2", "c2n(C)ncc2"])
def test_amide_not_ester_supplies_ring_oxygen(name, arm, ring):
    amide = "[15NH2]" + ring + "C(=[18O])N"
    ester = "C[C@H](F)[13C](=[17O])O" + arm
    goal = Chem.CanonSmiles("C[C@H](F)[13c]1[15n]" + ring + "c(=[18O])[nH]1")
    result = octk.reaction_outcomes(amide, name, ester)
    assert result["outcomes"] == [tuple(sorted((goal, arm + "O", "[17OH2]")))]
    assert not result["major_outcomes"]
    # The discarded oxygen isotope cannot be inferred from the product.
    stock = [amide, ester.replace("[17O]", "O")]
    route = octk.plan_retrosynthesis(goal, stock, max_steps=1, max_nodes=30, forward_depth=0,
        strict_stereo=True, carbon_stock=True, stock_only=True, review_competition=True,
        first_match=True, final_reaction=name, show=False)
    step, = route["steps"].itertuples()
    assert step.forward_product == goal
    assert {ref[1] for ref in step.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("amide,ester", [
    ("Nc1cccc(C(N)=O)c1", "CC(=O)OC"), ("Nc1ccccc1C(=O)NC", "CC(=O)OC"),
    ("Nc1ccccc1C(=O)N", "CC(=O)OC(C)C"), ("Nc1ccccc1C(=O)N", "O=C(OC)CCl"),
    ("Nc1ccccc1C(=O)N", "NCC(=O)OC"), ("Nc1ccccc1C(=O)N", "COC(=O)C=C"),
])
def test_ester_and_tether_scope(amide, ester):
    for name in a._STEPS:
        assert not octk.reaction_outcomes(amide, name, ester)["outcomes"]
