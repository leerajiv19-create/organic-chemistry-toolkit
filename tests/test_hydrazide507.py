import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _closures474 as rules


@pytest.mark.parametrize("name,ring", [
    (rules._THIOL, "c3nn[13c](S)[18o]3"), (rules._THIONE, "c3n[nH][13c](=S)[18o]3")])
def test_keep_diarylamine_and_both_tautomers(name, ring):
    aryl = "Fc1ccc(Nc2cccc(-{})c2)cc1"
    stock = [aryl.format("C(=[18O])NN"), "S=[13C]=S"]
    goal = Chem.CanonSmiles(aryl.format(ring))
    plan = octk.plan_retrosynthesis(goal, stock, max_steps=1, forward_depth=0,
        final_reaction=name, stock_only=True, carbon_stock=True,
        strict_stereo=True, review_competition=True, first_match=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.forward_product == goal and step.coproducts == ("S",)
    assert len(step.other_products) == 1 and step.selectivity == "unranked"
    assert {ref[1] for ref in step.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("site", ["N", "CN", "NCC", "CN(C)", "Nc1ccc(N)cc1", "O", "S"])
def test_additional_capture_sites_block_both_forms(site):
    for rule in (rules._THIOL, rules._THIONE):
        assert not octk.reaction_outcomes(site + "c1ccc(C(=O)NN)cc1", rule, "S=C=S")["outcomes"]
