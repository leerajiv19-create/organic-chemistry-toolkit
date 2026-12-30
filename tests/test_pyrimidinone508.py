import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _pyrimidinone508 as p


@pytest.mark.parametrize("alpha,site", [
    ("[13CH2]", "[13cH]"), ("[13C@H](CC)", "[13c](CC)"), ("[13C@@H](CC)", "[13c](CC)")])
def test_two_lactams_and_lactim_keep_oxygen_sources(alpha, site):
    ester = "C[17O]C(=[18O])" + alpha + "C(C)=[16O]"
    targets = ["Cc1nc(C)" + site + "c(=[18O])[nH]1",
               "Cc1[nH]c(C)" + site + "c(=[18O])n1",
               "Cc1nc(C)" + site + "c([18OH])n1"]
    names = list(p._STEPS)
    if alpha == "[13CH2]":
        names[-1] = "hydroxypyrimidine formation with an amidine"
    for name, target in zip(names, targets):
        result = octk.reaction_outcomes("CC(=N)N", name, ester)
        assert not result["invalid_outcomes"] and not result["major_outcomes"]
        assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (target, "C[17OH]", "[16OH2]"))))]


@pytest.mark.parametrize("name,_,__,___,feeds,products", tuple(p._families()))
def test_compare_fused_ring_forms(name, _, __, ___, feeds, products):
    route = octk.plan_retrosynthesis(products[0], feeds, final_reaction=name, max_steps=1,
        max_nodes=30, forward_depth=1, strict_stereo=True, stock_only=True, carbon_stock=True,
        review_competition=True, first_match=True, show=False)
    step, = route["steps"].itertuples()
    assert step.forward_product == Chem.CanonSmiles(products[0])
    assert step.selectivity == "unranked" and len(step.other_products) == 2
    assert len(step.route_origins) == 9


@pytest.mark.parametrize("ester", ["CC(=O)C(C)(C)C(=O)OC", "CC(=O)CCC(=O)OC",
                                    "NCC(=O)CC(=O)OC", "CC(=O)CC(=O)O"])
def test_no_aromatization_or_competing_amine(ester):
    for name in p._STEPS:
        assert not octk.reaction_outcomes("CC(=N)N", name, ester)["outcomes"]


def test_nitrile_and_ammonia_are_separate_required_feeds():
    stock = ["CC[13C]#N", "N", "CC(=O)CC(=O)OCCC"]

    def plan(feeds, depth):
        return octk.plan_retrosynthesis("CC[13c]1nc(C)cc(=O)[nH]1", feeds, max_steps=depth,
            max_nodes=30, forward_depth=0, strict_stereo=True, stock_only=True,
            carbon_stock=True, review_competition=True, first_match=True, show=False)

    first, last = plan(stock, 2)["steps"].itertuples()
    assert first.product in last.inputs and "CCCO" in last.coproducts
    assert len(last.route_origins) == 7
    assert not plan(stock, 1)["found"]
    assert not plan(stock[::2], 2)["found"]
