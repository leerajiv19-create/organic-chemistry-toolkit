import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _haloamide502 as h


@pytest.mark.parametrize("size", [5, 6])
@pytest.mark.parametrize("x,hx,index", [("[37Cl]", "[37ClH]", 0), ("[81Br]", "[81BrH]", 1), ("I", "I", 2)])
def test_alkylation_preserves_carbonyl_and_stereo(size, x, hx, index):
    chain = "C" * (size - 2)
    feed = "CC[C@H](C)[15NH][13C](=[18O])" + chain + x
    goal = "CC[C@H](C)[15N]1[13C](=[18O])" + chain + "1"
    name = h._STEPS[3 * (size - 5) + index]
    result = octk.plan_retrosynthesis(goal, [feed], final_reaction=name, forward_depth=0,
        max_steps=1, first_match=True, stock_only=True, carbon_stock=True, strict_stereo=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),) and step.coproducts == (hx,)
    assert step.product == Chem.CanonSmiles(goal)
    assert step.selectivity == "unranked"


@pytest.mark.parametrize("feed", [
    "CCNC(=O)CCCl", "CCNC(=O)CCCCCCl", "CCNC(=O)CCC(C)Cl", "CN(C)C(=O)CCCCl",
    "NCCNC(=O)CCCCl", "OCCNC(=O)CCCCl", "ClCCNC(=O)CCCCl", "CCNC(=O)CCCF",
])
def test_wrong_tether_or_competition(feed):
    assert all(not octk.reaction_outcomes(feed, name)["outcomes"] for name in h._STEPS)
