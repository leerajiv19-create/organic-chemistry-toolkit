"""Check offline queue ordering and the boundaries of the learned hint."""
import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._frontier import _priority_function
from organic_chemistry_toolkit._bond_ranker import _scores
from organic_chemistry_toolkit.route_planner import _step


def test_hybrid_bond_scores_correspond_after_atom_reordering():
    # The ester has no symmetry relating its carbonyl and alkoxy oxygens.
    forward = _scores("CC(=O)OC")
    reverse = _scores("COC(C)=O")
    new_ids = (3, 2, 4, 1, 0)
    assert len(forward) == len(reverse) == 4
    for (i, j), value in forward.items():
        assert value == pytest.approx(reverse[tuple(sorted((new_ids[i], new_ids[j])))], abs=1e-4)
    assert _scores("C"*73) == {}
    assert not _scores("O")


def test_product_bonds_include_heteroatom_joins_and_order_changes():
    ester = _step(("CC(=O)O", "CCO"), "esterification", "CCOC(C)=O", "test")
    assert ester["product_bond_edits"] == ((2, 3),)
    assert not ester["new_cc_bonds"]
    oxidation = _step(("CCO",), "PCC primary alcohol oxidation", "CC=O", "test")
    assert oxidation["product_bond_edits"] == ((1, 2),)
    addition = _step(("CC=O", "CC[Mg]Br"), "Grignard addition", "CCC(C)O", "test")
    assert addition["product_bond_edits"] == ((1, 2), (2, 4))
    assert addition["new_cc_bonds"] == ((1, 2),)


def test_ranker_influences_pending_leaves_but_not_exact_meetings():
    stock = ["CCCO", "CCCBr"]
    incoming = {"CCC=O": []}
    guided = _priority_function("guided", stock, incoming)
    learned = _priority_function("learned", stock, incoming)
    reverse = _priority_function("learned", stock[::-1], incoming)
    assert learned([], {"CCC=O"}) == guided([], {"CCC=O"})
    leaves = {"CCCCl", "CCCC#N"}
    assert learned([], leaves) == reverse([], leaves)
    score, bound = learned([], leaves)
    assert bound == guided([], leaves)[1]
    assert score != guided([], leaves)[0]


def test_hybrid_hint_only_changes_pending_mapped_steps():
    stock = ["CCO", "CC(=O)O"]
    incoming = {"CC=O": []}
    guided = _priority_function("guided", stock, incoming)
    hybrid = _priority_function("hybrid", stock, incoming)
    step = _step(tuple(stock), "esterification", "CCOC(C)=O", "test")
    assert hybrid([step], {"CC=O"}) == guided([step], {"CC=O"})
    pending = {"CCCl"}
    score, bound = guided([step], pending)
    adjusted, same_bound = hybrid([step], pending)
    assert bound == same_bound and 0 < abs(score-adjusted) <= 2
    for neutral in (dict(step, product_bond_edits=()), dict(step, check="unresolved")):
        assert hybrid([neutral], pending) == guided([neutral], pending)


@pytest.mark.parametrize("order", ["learned", "hybrid"])
def test_learned_order_requires_an_exact_carbon_donor(order):
    for donor in ("[13C-]#N", "[C-]#N"):
        result = octk.plan_retrosynthesis(
            "CCC[13C]#N", ["CCCCl", donor], search=order, max_steps=1,
            carbon_stock=True, max_nodes=20, show=False)
        assert bool(result["found"]) == (donor == "[13C-]#N")
        if result["found"]:
            assert ("starting material", donor, 0) in result["steps"].iloc[0].route_origins.values()


@pytest.mark.parametrize("order", ["learned", "hybrid"])
def test_learned_order_does_not_convert_a_stock_enantiomer_to_target(order):
    result = octk.plan_retrosynthesis(
        "C[C@H](F)CC", ["C[C@@H](F)CC"], search=order, max_steps=1,
        stock_only=True, max_nodes=10, show=False)
    assert not result["found"]


@pytest.mark.parametrize("order", ["guided", "learned", "hybrid"])
def test_first_match_saves_expansions_and_preserves_constraints(order):
    def solve(**options):
        return octk.plan_retrosynthesis(
            "CCC=O", ["CCCOC(C)=O"], max_steps=3, max_nodes=30, search=order,
            carbon_stock=True, review_competition=True, show=False, **options)

    full = solve(top=1)
    quick = solve(first_match=True)
    assert full["found"] > quick["found"] == 1
    assert quick["expanded"] < full["expanded"]
    assert quick["routes"].iloc[0].outside_stock == 0
    assert not quick["competition"].empty
    other = solve(first_match=True, exclude=[quick["steps"].iloc[0].reaction])
    assert other["found"] == 1
    assert quick["steps"].iloc[0].reaction not in set(other["steps"].reaction)


def test_first_match_never_stops_at_a_missing_donor_or_wrong_waypoint():
    def solve(stock, **options):
        return octk.plan_retrosynthesis(
            "CCC[13C]#N", stock, search="learned", first_match=True,
            max_steps=2, max_nodes=20, show=False, **options)

    assert not solve(["CCCCl"])["found"]
    stock = ["CCCCl", "[13CH]#N"]
    assert not solve(stock, via="CCCO", carbon_stock=True)["found"]
    traced = solve(stock, via="[13C-]#N", carbon_stock=True)
    assert traced["found"] == 1
    assert ("starting material", "[13CH]#N", 0) in traced["steps"].iloc[-1].route_origins.values()
    with pytest.raises(ValueError, match="strict stereo"):
        solve(stock, allow_target_variants=True)
    with pytest.raises(ValueError, match="inventory"):
        solve([])
