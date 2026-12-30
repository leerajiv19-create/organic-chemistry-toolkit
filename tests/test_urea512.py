import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners512 as p


@pytest.mark.parametrize("aryl", ["c3ccccc3", "c3cccnc3"])
def test_either_secondary_nitrogen(aryl):
    first = "[15NH]1CCC(N" + aryl + ")CC1"
    donor = "O=[13C]=Nc1ccc(F)cc1"
    arm = "[13C](=O)Nc2ccc(F)cc2"
    goals = [f"[15N]1({arm})CCC(N{aryl})CC1", f"[15NH]1CCC(N({arm}){aryl})CC1"]
    result = octk.reaction_outcomes(first, p._UREA, donor)
    assert set(result["outcomes"]) == {(Chem.CanonSmiles(x),) for x in goals}
    assert not result["major_outcomes"]
    for goal in goals:
        assert any(c["forward_reaction"] == p._UREA and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == set(map(Chem.CanonSmiles, (first, donor)))
                   for c in octk.retrosynthesis(goal, return_details=True))
        route = octk.plan_retrosynthesis(goal, [first, donor], stock_only=True, carbon_stock=True,
            max_steps=1, max_nodes=30, forward_depth=0, first_match=True, strict_stereo=True,
            review_competition=True, final_reaction=p._UREA, show=False)
        step, = route["steps"].itertuples()
        assert len(step.other_products) == 1


@pytest.mark.parametrize("amine,donor", [
    ("CNC", "O=C=Nc1ccccc1"), ("CNCCN", "O=C=Nc1ccccc1"),
    ("CNCCNC", "O=C=NCC"), ("CNCCNC", "O=C=Nc1ccc(N)cc1"),
    ("CNCCNCCO", "O=C=Nc1ccccc1"), ("CNCCNC(=O)C", "O=C=Nc1ccccc1"),
    ("CNCCNCCNC", "O=C=Nc1ccccc1"), ("CNCCNC", "O=C=Nc1ccc(N=C=O)cc1"),
])
def test_requires_two_secondary_sites_and_one_donor(amine, donor):
    assert not octk.reaction_outcomes(amine, p._UREA, donor)["outcomes"]
