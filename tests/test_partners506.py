"""Distinct feeds, regioisomers, coproducts and exact temporary ester arms."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners506 as p
from organic_chemistry_toolkit import _snar469 as snar


def plan(goal, stock, **kwargs):
    limits = dict(max_steps=1, max_nodes=30, forward_depth=0, first_match=True,
                  strict_stereo=True, review_competition=True, stock_only=True,
                  carbon_stock=True, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(limits | kwargs))


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_terminal_attack_retains_other_bond(tag):
    stock = [f"C[C{tag}H]1C[18O]1", "C[15NH]C"]
    goal = f"C[C{tag}H]([18OH])C[15N](C)C"
    step, = plan(goal, stock, final_reaction=p._OPEN)["steps"].itertuples()
    assert step.forward_product == Chem.CanonSmiles(goal)
    assert not step.coproducts


def test_triflate_group_departs_with_its_carbon():
    donor = "O=S(=O)(Oc1ccc(F)cc1)C(F)(F)F"
    goal = "OC[13C]#Cc1ccc(F)cc1"
    step, = plan(goal, [donor, "C#[13C]CO"], final_reaction=p._TRIFLATE)["steps"].itertuples()
    assert step.coproducts == ("O=S(=O)(O)C(F)(F)F",)
    assert Counter(x[1] for x in step.route_origins.values()) == {
        Chem.CanonSmiles(donor): 6, Chem.CanonSmiles("C#[13C]CO"): 3}


@pytest.mark.parametrize("rule,center,ring", [
    (p._ISOXAZOLE, "[13CH2]", "[13cH]"), (p._BRANCHED, "[13CH](C)", "[13c](C)")])
def test_both_orientations_replay(rule, center, ring):
    stock = [f"CCC(=O){center}C(C)=O", "[15NH2][18OH]"]
    goals = {Chem.CanonSmiles(f"CCc1{ring}c(C){pair}1") for pair in ("[15n][18o]", "[18o][15n]")}
    report = octk.reaction_outcomes(stock[0], rule, stock[1])
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {(goal, "O", "O") for goal in goals}
    for goal in goals:
        step, = plan(goal, stock, final_reaction=rule)["steps"].itertuples()
        assert step.coproducts == ("O", "O")
        assert set(step.other_products) == set(report["outcomes"]) - {(goal, "O", "O")}


@pytest.mark.parametrize("rule,feed,partner", [
    (p._ISOXAZOLE, "CC(=O)CC(=O)OC", "NO"), (p._ISOXAZOLE, "CC(=O)CC(C)=O", "NOC"),
    (p._BRANCHED, "CC(=O)C(C)(C)C(C)=O", "NO"), (p._ISOXAZOLE, "CC(=O)CC(=O)CC(C)=O", "NO"),
    (p._TRIFLATE, "CS(=O)(=O)Oc1ccccc1", "C#CC"),
    (p._TRIFLATE, "FC(F)(F)S(=O)(=O)Oc1ccccc1", "CC#CC"),
    (p._OPEN, "CC1CO1", "CN"), (p._OPEN, "CC1CO1", "CNCCN"),
    (p._OPEN, "CC1OC1C", "CNC"), (p._OPEN, "ClCC1CO1", "CNC")])
def test_wrong_partners_or_competing_sites(rule, feed, partner):
    assert not octk.reaction_outcomes(feed, rule, partner)["outcomes"]


def test_two_snar_steps_use_real_alcohol_and_keep_competition():
    goal = "O=C(O)c1ccc(N2CCCC2)cc1NCC"
    stock = ["O=C(O)c1ccc(F)cc1F", "C[13CH2]O", "CCN", "C1CCNC1"]
    route = plan(goal, stock, max_steps=4, forward_depth=1, final_reaction="ester hydrolysis")
    start, first, second, end = route["steps"].itertuples()
    assert start.reaction == "esterification" and start.product in first.inputs
    assert {first.reaction, second.reaction} == set(snar._ARYL[:2])
    assert first.other_products and first.product in second.inputs
    assert second.product in end.inputs and "13C" in second.product
    assert len(end.route_origins) == 13
    assert all("13C" not in ref[1] for ref in end.route_origins.values())
    for options in (dict(max_steps=3), dict(max_steps=4, exclude=[first.reaction])):
        assert not plan(goal, stock, forward_depth=1, via=start.product,
                        final_reaction="ester hydrolysis", **options)["found"]
