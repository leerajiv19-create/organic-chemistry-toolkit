"""Autonomous search must derive each intermediate from the supplied stock."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


def search(target, stock, steps, **kwargs):
    result = kit.plan_retrosynthesis(target, stock, max_steps=steps, stock_only=True,
                                     show=False, **kwargs)
    if result["found"]:
        for _, route in result["steps"].groupby("route"):
            available = set(map(Chem.CanonSmiles, stock))
            for row in route.itertuples():
                assert set(row.inputs) <= available
                replay = kit.reaction_outcomes(row.inputs[0], row.reaction, *row.inputs[1:])
                assert not replay["blocked"] and not replay["hit_match_cap"] and not replay["invalid_outcomes"]
                assert any(row.product in group for group in replay["outcomes"])
                available.add(row.product)
            assert row.product == Chem.CanonSmiles(target)
    return result


def test_second_level_meets_two_independent_preparations():
    target, stock = "CCC(=O)NCC", ["C=CC(=O)OC", "CCBr"]
    options = dict(forward_depth=2, max_nodes=90, carbon_stock=True)
    assert not search(target, stock, 2, **options)["found"]
    r = search(target, stock, 3, **options)
    assert r["routes"].iloc[0].longest_branch == 2
    assert r["routes"].iloc[0].joins == (3,)
    assert r["steps"].iloc[2].depends_on == (1, 2)
    assert r["steps"].iloc[2].reaction == "ester aminolysis"
    assert not search(target, stock, 3, exclude=["ester aminolysis"], **options)["found"]


def test_reused_intermediate_is_counted_once_and_split():
    r = search("CCOC(C)=O", ["CCBr"], 3, carbon_stock=True)
    # Direct carboxylate substitution consumes fresh bromide; only the
    # esterification route splits the prepared ethanol between branches.
    shared, = [row for row in r["routes"].itertuples() if row.shared_intermediates == ("CCO",)]
    steps = r["steps"].query("route == @shared.route")
    assert steps.reaction.tolist() == [
        "halide to alcohol", "Jones primary alcohol oxidation", "esterification"]
    assert steps.iloc[0].uses == 2
    assert shared.longest_branch == 3


def test_explicit_benzoyl_donor_required_for_all_carbon_stock():
    target = "O=C(OCc1ccccc1)c1ccccc1"
    alcohol, donor = "OCc1ccccc1", "O=C(Cl)c1ccccc1"
    assert not search(target, [alcohol], 1, carbon_stock=True)["found"]
    step = search(target, [alcohol, donor], 1, carbon_stock=True)["steps"].iloc[0]
    assert {origin[1] for origin in step.route_origins.values()} == {alcohol, donor}


@pytest.mark.parametrize("target,stock,mask,operation", [
    ("CCC(=O)CCCCO", ["CCC(=O)CCCC(=O)OCC"], "cyclic ketal protection", "LiAlH4 ester reduction"),
    ("CC(=O)CCCCO", ["CC(O)CCCCO"], "TBS alcohol protection", "PCC secondary alcohol oxidation"),
    ("CCC(=C)CC=O", ["CCC(=O)CC=O"], "cyclic acetal protection", "Wittig methylenation"),
    ("CC(O)CCCC=O", ["O=CCCCBr", "CC=O"], "cyclic acetal protection", "Grignard formation"),
])
def test_masks_are_prepared_and_released(target, stock, mask, operation):
    steps = 4 if len(stock) == 2 else 3
    r = search(target, stock, steps, max_nodes=90)
    first = r["steps"].query("route == 1")
    assert first.reaction.tolist()[:2] == [mask, operation]
    assert "deprotection" in first.iloc[-1].reaction
    for control in (dict(protection=False), dict(exclude=[first.iloc[-1].reaction])):
        other = search(target, stock, steps, **control)
        assert not other["found"] or mask not in set(other["steps"].reaction)


def test_nonpreferred_regioisomer_can_be_excluded():
    args = "CC(C)c1cccc(Br)c1", ["CC(C)c1ccccc1"], 1
    step = search(*args)["steps"].iloc[0]
    assert step.selectivity == "minor" and step.other_products
    assert not search(*args, avoid_minor=True)["found"]
    with pytest.raises(ValueError, match="template"):
        search(*args, exclude=["unknown template"])


def test_fused_precursor_has_eleven_stock_carbons_but_is_not_an_ordinary_dienophile():
    acid = "O=C(O)c1cccc2ccccc12"
    r = search(acid, ["C=CCCC(=O)Cl", "c1ccccc1"], 5, max_nodes=180, carbon_stock=True)
    assert "tetralin aromatization" in set(r["steps"].reaction)
    assert len(r["steps"].iloc[-1].route_origins) == 11
    assert not kit.reaction_outcomes("C=CC=C", "Diels-Alder", acid)["outcomes"]
    assert kit.reaction_outcomes("C[13CH2]c1ccccc1", "benzylic oxidation")["outcomes"] == [
        ("O=[13C](O)c1ccccc1",)]


@pytest.mark.parametrize("electrophile,acid", [
    ("BrCCCCCl", "O=C(O)C1CCCC1"), ("BrCCCCl", "O=C(O)C1CCC1")
])
def test_ring_size_and_discarded_ester_groups(electrophile, acid):
    start = ["CCOC(=O)CC(=O)OCC", electrophile]
    net = "diethyl malonate hydrolysis and decarboxylation"
    short = search(acid, start, 3, carbon_stock=True, max_nodes=90)
    final = short["steps"].query("route == 1").iloc[-1]
    assert final.reaction == net and sorted(final.coproducts) == ["CCO", "CCO", "O=C=O"]
    assert sorted(i for _, source, i in final.route_origins.values() if source == start[0]) in (
        [3, 5], [5, 6])
    assert not search(acid, start, 2, carbon_stock=True)["found"]
    # Isolate the stepwise route to check each separate ester cleavage.
    r = search(acid, start, 5, carbon_stock=True, max_nodes=90, exclude=[net])
    assert r["steps"].query("route == 1").reaction.tolist().count("ester hydrolysis") == 2
    assert not search(acid, start, 4, carbon_stock=True, exclude=[net])["found"]
