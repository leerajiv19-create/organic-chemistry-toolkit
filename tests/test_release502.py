import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _release502 as r


@pytest.mark.parametrize("name,feed,goal", [
    (r._STEPS[0], "CC[C@H](C)[15NH][13C](=[18O])C(F)(F)F", "CC[C@H](C)[15NH2]"),
    (r._STEPS[1], "C=CCOc1ccc(C[15N](C)[13C](=[18O])C(F)(F)F)cc1", "C=CCOc1ccc(C[15NH]C)cc1"),
])
def test_exact_lost_arm(name, feed, goal):
    result = octk.plan_retrosynthesis(goal, [feed], max_steps=1, forward_depth=0, final_reaction=name,
        strict_stereo=True, stock_only=True, carbon_stock=True, first_match=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert step.coproducts == (Chem.CanonSmiles("O[13C](=[18O])C(F)(F)F"),)
    assert step.product == Chem.CanonSmiles(goal)
    assert not octk.plan_retrosynthesis(goal, [feed.replace("C(F)(F)F", "C")], max_steps=1,
        final_reaction=name, stock_only=True, carbon_stock=True, show=False)["found"]


@pytest.mark.parametrize("feed", ["CCNC(=O)C", "CCNC(=O)C(F)F", "CCOC(=O)CNC(=O)C(F)(F)F",
                                  "O=C(Nc1ccccc1)C(F)(F)F", "ClCCNC(=O)C(F)(F)F"])
def test_wrong_arm_or_competition(feed):
    assert all(not octk.reaction_outcomes(feed, n)["outcomes"] for n in r._STEPS)
